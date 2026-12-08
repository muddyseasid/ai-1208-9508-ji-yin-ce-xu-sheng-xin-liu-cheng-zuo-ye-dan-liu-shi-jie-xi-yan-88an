from __future__ import annotations

import json
import threading

from seq_bioflow_parser.bio_pipeline_fsm.contracts import (
    PipelineStage,
    PipelineStepFrame,
    StepFaultEvent,
)
from seq_bioflow_parser.contamination_shield.contracts import BarcodeCandidate, ViolationCode
from seq_bioflow_parser.contamination_shield.service import ContaminationShield
from seq_bioflow_parser.job_commit_arbiter.contracts import (
    ArbiterDisposition,
    EarlyEmitEvent,
    SessionCommitReport,
    StepArbitrationOutcome,
)
from seq_bioflow_parser.runsheet_wal_catalog.contracts import (
    BarcodeRegistration,
    CatalogPolicySnapshot,
    CommittedStepRecord,
    IdempotencyConflictError,
    OptimisticLockError,
)
from seq_bioflow_parser.runsheet_wal_catalog.service import RunsheetWalCatalog
from seq_bioflow_parser.tainted_step_jail.contracts import QuarantineCategory, QuarantineTicket
from seq_bioflow_parser.tainted_step_jail.service import TaintedStepJail


def _violation_to_category(code: ViolationCode | None) -> QuarantineCategory:
    if code == ViolationCode.VERSION_MISMATCH:
        return QuarantineCategory.VERSION_FENCED
    if code == ViolationCode.TOOL_POLICY_VIOLATION:
        return QuarantineCategory.TOOL_POLICY
    return QuarantineCategory.CONTAMINATION_OR_BARCODE


class JobCommitArbiter:
    """Arbitrates incremental readonly early-emits vs buffered contamination-checked atomic commits."""

    def __init__(
        self,
        catalog: RunsheetWalCatalog,
        shield: ContaminationShield,
        jail: TaintedStepJail,
    ) -> None:
        self._catalog = catalog
        self._shield = shield
        self._jail = jail
        self._lock = threading.RLock()
        self._pending: dict[str, list[tuple[str, PipelineStepFrame, CatalogPolicySnapshot]]] = {}
        self._early_events: dict[str, list[EarlyEmitEvent]] = {}

    @staticmethod
    def is_readonly_step(frame: PipelineStepFrame, catalog: CatalogPolicySnapshot) -> bool:
        if frame.stage not in (PipelineStage.HEADER, PipelineStage.QC):
            return False
        readonly_tools = set(catalog.readonly_tools)
        return all(tc.tool_name in readonly_tools for tc in frame.tool_calls)

    def pending_count(self, session_id: str) -> int:
        with self._lock:
            return len(self._pending.get(session_id, ()))

    def list_early_events(self, session_id: str) -> list[EarlyEmitEvent]:
        with self._lock:
            return list(self._early_events.get(session_id, ()))

    def submit_frame(
        self,
        session_id: str,
        run_id: str,
        frame: PipelineStepFrame,
        bound_catalog: CatalogPolicySnapshot,
    ) -> StepArbitrationOutcome:
        active = self._catalog.get_active_catalog()
        if active.revision != bound_catalog.revision:
            self._quarantine_stale_session_locked(session_id, bound_catalog.revision, active.revision)
            ticket = self._jail.quarantine_rejected_frame(
                session_id=session_id,
                frame=frame,
                reason_code="VERSION_FENCED",
                detail=(
                    f"Frame rejected because session revision {bound_catalog.revision} "
                    f"lags active revision {active.revision}"
                ),
                catalog_revision=bound_catalog.revision,
                category=QuarantineCategory.VERSION_FENCED,
                all_violation_codes=("VERSION_MISMATCH",),
            )
            return StepArbitrationOutcome(
                disposition=ArbiterDisposition.FENCED_STALE,
                step_seq=frame.step_seq,
                step_name=frame.step_name,
                stage=frame.stage.value,
                quarantine_ticket=ticket,
                primary_violation="VERSION_MISMATCH",
                all_violations=("VERSION_MISMATCH",),
            )

        if self.is_readonly_step(frame, bound_catalog):
            declared_genome = frame.fields.get("ref_genome")
            if declared_genome is not None and str(declared_genome) != bound_catalog.genome_version:
                ticket = self._jail.quarantine_rejected_frame(
                    session_id=session_id,
                    frame=frame,
                    reason_code=ViolationCode.VERSION_MISMATCH.value,
                    detail=(
                        f"Readonly step declared ref_genome '{declared_genome}' "
                        f"instead of '{bound_catalog.genome_version}'"
                    ),
                    catalog_revision=bound_catalog.revision,
                    category=QuarantineCategory.VERSION_FENCED,
                    all_violation_codes=(ViolationCode.VERSION_MISMATCH.value,),
                )
                return StepArbitrationOutcome(
                    disposition=ArbiterDisposition.QUARANTINED,
                    step_seq=frame.step_seq,
                    step_name=frame.step_name,
                    stage=frame.stage.value,
                    quarantine_ticket=ticket,
                    primary_violation=ViolationCode.VERSION_MISMATCH.value,
                    all_violations=(ViolationCode.VERSION_MISMATCH.value,),
                )

            early = EarlyEmitEvent(
                session_id=session_id,
                run_id=run_id,
                step_seq=frame.step_seq,
                step_name=frame.step_name,
                stage=frame.stage.value,
                sample_id=str(frame.fields.get("sample_id") or ""),
                catalog_revision=bound_catalog.revision,
                genome_version=bound_catalog.genome_version,
                summary_fields=dict(frame.fields),
                tool_calls=tuple(tc.to_dict() for tc in frame.tool_calls),
                payload_digest=frame.payload_digest,
            )
            with self._lock:
                self._early_events.setdefault(session_id, []).append(early)
            return StepArbitrationOutcome(
                disposition=ArbiterDisposition.EARLY_EMITTED,
                step_seq=frame.step_seq,
                step_name=frame.step_name,
                stage=frame.stage.value,
                early_event=early,
            )

        with self._lock:
            self._pending.setdefault(session_id, []).append((run_id, frame, bound_catalog))
        return StepArbitrationOutcome(
            disposition=ArbiterDisposition.BUFFERED_PENDING,
            step_seq=frame.step_seq,
            step_name=frame.step_name,
            stage=frame.stage.value,
        )

    def handle_fsm_fault(
        self,
        session_id: str,
        fault: StepFaultEvent,
        bound_catalog: CatalogPolicySnapshot,
    ) -> StepArbitrationOutcome:
        ticket = self._jail.quarantine_fsm_fault(
            session_id=session_id,
            fault=fault,
            catalog_revision=bound_catalog.revision,
        )
        return StepArbitrationOutcome(
            disposition=ArbiterDisposition.QUARANTINED,
            step_seq=fault.step_seq,
            step_name=fault.step_name,
            stage="fault",
            quarantine_ticket=ticket,
            primary_violation=fault.fault_code.value,
            all_violations=(fault.fault_code.value,),
        )

    def fence_stale_buffers(self, active_revision: int) -> dict[str, list[QuarantineTicket]]:
        fenced_report: dict[str, list[QuarantineTicket]] = {}
        with self._lock:
            stale_sessions = [
                sid
                for sid, items in self._pending.items()
                if items and items[0][2].revision != active_revision
            ]
        for sid in stale_sessions:
            with self._lock:
                items = self._pending.pop(sid, [])
            if not items:
                continue
            bound_rev = items[0][2].revision
            frames = [frame for _, frame, _ in items]
            fenced_report[sid] = self._jail.quarantine_stale_batch(
                session_id=sid,
                frames=frames,
                bound_revision=bound_rev,
                active_revision=active_revision,
            )
        return fenced_report

    def flush_and_commit_session(
        self,
        session_id: str,
        run_id: str,
        bound_catalog: CatalogPolicySnapshot,
    ) -> SessionCommitReport:
        with self._lock:
            pending_items = self._pending.pop(session_id, [])
            early_count = len(self._early_events.get(session_id, ()))

        active = self._catalog.get_active_catalog()
        if active.revision != bound_catalog.revision:
            frames = [frame for _, frame, _ in pending_items]
            tickets = self._jail.quarantine_stale_batch(
                session_id=session_id,
                frames=frames,
                bound_revision=bound_catalog.revision,
                active_revision=active.revision,
            )
            outcomes = tuple(
                StepArbitrationOutcome(
                    disposition=ArbiterDisposition.FENCED_STALE,
                    step_seq=frame.step_seq,
                    step_name=frame.step_name,
                    stage=frame.stage.value,
                    quarantine_ticket=ticket,
                    primary_violation="VERSION_MISMATCH",
                    all_violations=("VERSION_MISMATCH",),
                )
                for frame, ticket in zip(frames, tickets)
            )
            return SessionCommitReport(
                session_id=session_id,
                run_id=run_id,
                bound_revision=bound_catalog.revision,
                active_revision=active.revision,
                fenced_stale=True,
                early_emitted_count=early_count,
                committed_count=0,
                replayed_count=0,
                quarantined_count=len(tickets),
                outcomes=outcomes,
            )

        accepted_barcodes: list[BarcodeCandidate] = []
        outcomes_list: list[StepArbitrationOutcome] = []
        committed_count = 0
        replayed_count = 0
        quarantined_count = 0
        fenced_during_commit = False

        for item_run_id, frame, frame_catalog in pending_items:
            if fenced_during_commit:
                latest_rev = self._catalog.get_active_catalog().revision
                ticket = self._jail.quarantine_stale_batch(
                    session_id, [frame], frame_catalog.revision, latest_rev
                )[0]
                quarantined_count += 1
                outcomes_list.append(
                    StepArbitrationOutcome(
                        disposition=ArbiterDisposition.FENCED_STALE,
                        step_seq=frame.step_seq,
                        step_name=frame.step_name,
                        stage=frame.stage.value,
                        quarantine_ticket=ticket,
                        primary_violation="VERSION_MISMATCH",
                        all_violations=("VERSION_MISMATCH",),
                    )
                )
                continue

            verdict = self._shield.evaluate_frame(
                frame=frame,
                run_id=item_run_id,
                bound_catalog=frame_catalog,
                session_barcodes=accepted_barcodes,
            )
            if not verdict.allowed:
                all_codes = tuple(v.code.value for v in verdict.violations)
                primary = verdict.primary_reason
                detail = "; ".join(v.detail for v in verdict.violations)
                ticket = self._jail.quarantine_rejected_frame(
                    session_id=session_id,
                    frame=frame,
                    reason_code=primary.value if primary else "REJECTED",
                    detail=detail,
                    catalog_revision=frame_catalog.revision,
                    category=_violation_to_category(primary),
                    all_violation_codes=all_codes,
                )
                quarantined_count += 1
                outcomes_list.append(
                    StepArbitrationOutcome(
                        disposition=ArbiterDisposition.QUARANTINED,
                        step_seq=frame.step_seq,
                        step_name=frame.step_name,
                        stage=frame.stage.value,
                        quarantine_ticket=ticket,
                        primary_violation=primary.value if primary else None,
                        all_violations=all_codes,
                    )
                )
                continue

            idem_key = f"{item_run_id}:{frame.step_seq}:{frame.step_name}"
            sample_id = str(frame.fields.get("sample_id") or "")
            step_record = CommittedStepRecord(
                idempotency_key=idem_key,
                session_id=session_id,
                run_id=item_run_id,
                step_seq=frame.step_seq,
                step_name=frame.step_name,
                stage=frame.stage.value,
                sample_id=sample_id,
                genome_version=frame_catalog.genome_version,
                catalog_revision=frame_catalog.revision,
                payload_digest=frame.payload_digest,
                payload_json=json.dumps(frame.to_dict(), sort_keys=True, ensure_ascii=False),
            )
            barcode_reg = None
            if verdict.barcode_candidate is not None:
                bc = verdict.barcode_candidate
                barcode_reg = BarcodeRegistration(
                    run_id=bc.run_id,
                    lane=bc.lane,
                    sample_id=bc.sample_id,
                    i7_index=bc.i7_index,
                    i5_index=bc.i5_index,
                    catalog_revision=frame_catalog.revision,
                    session_id=session_id,
                )

            try:
                saved = self._catalog.commit_step_atomic(
                    step=step_record,
                    expected_revision=frame_catalog.revision,
                    barcode=barcode_reg,
                )
            except OptimisticLockError as exc:
                fenced_during_commit = True
                ticket = self._jail.quarantine_stale_batch(
                    session_id, [frame], frame_catalog.revision, exc.actual_revision
                )[0]
                quarantined_count += 1
                outcomes_list.append(
                    StepArbitrationOutcome(
                        disposition=ArbiterDisposition.FENCED_STALE,
                        step_seq=frame.step_seq,
                        step_name=frame.step_name,
                        stage=frame.stage.value,
                        idempotency_key=idem_key,
                        quarantine_ticket=ticket,
                        primary_violation="VERSION_MISMATCH",
                        all_violations=("VERSION_MISMATCH",),
                    )
                )
                continue
            except IdempotencyConflictError as exc:
                ticket = self._jail.quarantine_rejected_frame(
                    session_id=session_id,
                    frame=frame,
                    reason_code="IDEMPOTENCY_CONFLICT",
                    detail=str(exc),
                    catalog_revision=frame_catalog.revision,
                    category=QuarantineCategory.IDEMPOTENCY_CONFLICT,
                    all_violation_codes=("IDEMPOTENCY_CONFLICT",),
                )
                quarantined_count += 1
                outcomes_list.append(
                    StepArbitrationOutcome(
                        disposition=ArbiterDisposition.QUARANTINED,
                        step_seq=frame.step_seq,
                        step_name=frame.step_name,
                        stage=frame.stage.value,
                        idempotency_key=idem_key,
                        quarantine_ticket=ticket,
                        primary_violation="IDEMPOTENCY_CONFLICT",
                        all_violations=("IDEMPOTENCY_CONFLICT",),
                    )
                )
                continue

            if verdict.barcode_candidate is not None:
                accepted_barcodes.append(verdict.barcode_candidate)
            if saved.replayed:
                replayed_count += 1
                disp = ArbiterDisposition.REPLAYED_IDEMPOTENT
            else:
                committed_count += 1
                disp = ArbiterDisposition.COMMITTED
            outcomes_list.append(
                StepArbitrationOutcome(
                    disposition=disp,
                    step_seq=frame.step_seq,
                    step_name=frame.step_name,
                    stage=frame.stage.value,
                    idempotency_key=idem_key,
                    committed_record=saved,
                )
            )

        final_active = self._catalog.get_active_catalog().revision
        return SessionCommitReport(
            session_id=session_id,
            run_id=run_id,
            bound_revision=bound_catalog.revision,
            active_revision=final_active,
            fenced_stale=fenced_during_commit,
            early_emitted_count=early_count,
            committed_count=committed_count,
            replayed_count=replayed_count,
            quarantined_count=quarantined_count,
            outcomes=tuple(outcomes_list),
        )

    def _quarantine_stale_session_locked(
        self, session_id: str, bound_revision: int, active_revision: int
    ) -> list[QuarantineTicket]:
        with self._lock:
            pending_items = self._pending.pop(session_id, [])
        if not pending_items:
            return []
        return self._jail.quarantine_stale_batch(
            session_id=session_id,
            frames=[frame for _, frame, _ in pending_items],
            bound_revision=bound_revision,
            active_revision=active_revision,
        )
