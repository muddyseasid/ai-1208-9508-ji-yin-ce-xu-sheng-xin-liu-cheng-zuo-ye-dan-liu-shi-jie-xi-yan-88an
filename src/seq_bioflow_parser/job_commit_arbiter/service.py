from __future__ import annotations

import json
import threading

from seq_bioflow_parser.bio_pipeline_fsm.contracts import (
    PipelineStage,
    PipelineStepFrame,
    StepFaultEvent,
)
from seq_bioflow_parser.contamination_shield.barcode_orientation import (
    IndexedBarcode,
    LaneBarcodeIndex,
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
    if code == ViolationCode.BARCODE_END_MISSING:
        return QuarantineCategory.BARCODE_END_MISSING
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
        # Shared O(1) exact end-orientation index. It is seeded from the
        # durable ledger so historical batches keep blocking cross-batch
        # collisions, and the same instance is wired into the shield so feed
        # and seal checks see one consistent admission view.
        self._lane_index = LaneBarcodeIndex()
        # Seed from the durable ledger via a lean projection so historical
        # batches keep blocking cross-batch collisions without duplicating full
        # registration dataclasses on top of the index's own string table.
        for run_id, lane, sample_id, i7, i5, session_id in catalog.iter_barcode_ends():
            self._lane_index.add(
                IndexedBarcode(
                    run_id=run_id,
                    lane=lane,
                    sample_id=sample_id,
                    i7_index=i7,
                    i5_index=i5,
                    session_id=session_id,
                )
            )
        if shield.lane_index is None:
            shield = ContaminationShield(
                catalog, lane_index=self._lane_index, enable_hamming_scan=False
            )
        self._shield = shield
        self._jail = jail
        self._lock = threading.RLock()
        self._pending: dict[str, list[tuple[str, PipelineStepFrame, CatalogPolicySnapshot]]] = {}
        self._early_events: dict[str, list[EarlyEmitEvent]] = {}

    @property
    def lane_index(self) -> LaneBarcodeIndex:
        return self._lane_index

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

        # Outcomes keyed by the original pending position so the final tuple
        # preserves frame arrival order across the two commit phases.
        ordered_outcomes: dict[int, StepArbitrationOutcome] = {}
        committed_count = 0
        replayed_count = 0
        quarantined_count = 0

        # Phase 1: run every rule (version, end-orientation collision, missing
        # barcode end, contamination, tool policy, Q30) and partition frames
        # into rejected vs accepted. Accepted barcodes are fed back into the
        # pool so later same-session frames see earlier admissions.
        accepted: list[
            tuple[int, str, PipelineStepFrame, CatalogPolicySnapshot, str, CommittedStepRecord, BarcodeRegistration | None, BarcodeCandidate | None]
        ] = []
        accepted_barcodes: list[BarcodeCandidate] = []
        # Tentative index entries added during phase 1, so later frames in the
        # same session are checked against earlier accepted ones. They are
        # rolled back if the WAL commit fences the whole batch.
        tentative_index_entries: list[IndexedBarcode] = []
        for position, (item_run_id, frame, frame_catalog) in enumerate(pending_items):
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
                ordered_outcomes[position] = StepArbitrationOutcome(
                    disposition=ArbiterDisposition.QUARANTINED,
                    step_seq=frame.step_seq,
                    step_name=frame.step_name,
                    stage=frame.stage.value,
                    quarantine_ticket=ticket,
                    primary_violation=primary.value if primary else None,
                    all_violations=all_codes,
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
            accepted.append(
                (
                    position,
                    item_run_id,
                    frame,
                    frame_catalog,
                    idem_key,
                    step_record,
                    barcode_reg,
                    verdict.barcode_candidate,
                )
            )
            if verdict.barcode_candidate is not None:
                bc0 = verdict.barcode_candidate
                accepted_barcodes.append(bc0)
                # Reuse the candidate's strings rather than copying them.
                tentative = IndexedBarcode(
                    run_id=bc0.run_id,
                    lane=bc0.lane,
                    sample_id=bc0.sample_id,
                    i7_index=bc0.i7_index,
                    i5_index=bc0.i5_index,
                    session_id=session_id,
                )
                self._lane_index.add(tentative)
                tentative_index_entries.append(tentative)

        # Phase 2: persist all accepted steps in one WAL transaction. A stale
        # revision fences the whole batch atomically, preserving the original
        # optimistic-lock semantics without per-step BEGIN/COMMIT overhead.
        fenced_during_commit = False
        if accepted:
            # Reuse the records already held in ``accepted`` rather than
            # building a parallel list of tuples (avoids a large transient).
            commit_items = [(entry[5], entry[6]) for entry in accepted]
            common_revision = accepted[0][3].revision
            try:
                saved_results = self._catalog.commit_steps_atomic(
                    items=commit_items, expected_revision=common_revision
                )
            except OptimisticLockError as exc:
                fenced_during_commit = True
                # Nothing was persisted; undo the tentative index reservations
                # so the samples remain admissible in a corrected re-submission.
                for tentative in tentative_index_entries:
                    self._lane_index.remove(tentative)
                frames = [frame for _, _, frame, _, _, _, _, _ in accepted]
                tickets = self._jail.quarantine_stale_batch(
                    session_id, frames, common_revision, exc.actual_revision
                )
                for (position, _rid, frame, _fc, _idem, _sr, _br, _bc), ticket in zip(accepted, tickets):
                    quarantined_count += 1
                    ordered_outcomes[position] = StepArbitrationOutcome(
                        disposition=ArbiterDisposition.FENCED_STALE,
                        step_seq=frame.step_seq,
                        step_name=frame.step_name,
                        stage=frame.stage.value,
                        quarantine_ticket=ticket,
                        primary_violation="VERSION_MISMATCH",
                        all_violations=("VERSION_MISMATCH",),
                    )
            else:
                for (
                    position,
                    item_run_id,
                    frame,
                    frame_catalog,
                    idem_key,
                    step_record,
                    barcode_reg,
                    barcode_candidate,
                ), (saved, conflict) in zip(accepted, saved_results):
                    if conflict is not None:
                        ticket = self._jail.quarantine_rejected_frame(
                            session_id=session_id,
                            frame=frame,
                            reason_code="IDEMPOTENCY_CONFLICT",
                            detail=str(conflict),
                            catalog_revision=frame_catalog.revision,
                            category=QuarantineCategory.IDEMPOTENCY_CONFLICT,
                            all_violation_codes=("IDEMPOTENCY_CONFLICT",),
                        )
                        quarantined_count += 1
                        ordered_outcomes[position] = StepArbitrationOutcome(
                            disposition=ArbiterDisposition.QUARANTINED,
                            step_seq=frame.step_seq,
                            step_name=frame.step_name,
                            stage=frame.stage.value,
                            idempotency_key=idem_key,
                            quarantine_ticket=ticket,
                            primary_violation="IDEMPOTENCY_CONFLICT",
                            all_violations=("IDEMPOTENCY_CONFLICT",),
                        )
                        continue

                    # Publish the admitted barcode into the shared O(1) index
                    # exactly when its ledger write succeeded.
                    if barcode_candidate is not None and barcode_reg is not None:
                        self._lane_index.add(
                            IndexedBarcode(
                                run_id=barcode_reg.run_id,
                                lane=barcode_reg.lane,
                                sample_id=barcode_reg.sample_id,
                                i7_index=barcode_reg.i7_index,
                                i5_index=barcode_reg.i5_index,
                                session_id=barcode_reg.session_id,
                            )
                        )
                    if saved.replayed:
                        replayed_count += 1
                        disp = ArbiterDisposition.REPLAYED_IDEMPOTENT
                    else:
                        committed_count += 1
                        disp = ArbiterDisposition.COMMITTED
                    ordered_outcomes[position] = StepArbitrationOutcome(
                        disposition=disp,
                        step_seq=frame.step_seq,
                        step_name=frame.step_name,
                        stage=frame.stage.value,
                        idempotency_key=idem_key,
                        committed_record=saved,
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
            outcomes=tuple(ordered_outcomes[pos] for pos in sorted(ordered_outcomes)),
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
