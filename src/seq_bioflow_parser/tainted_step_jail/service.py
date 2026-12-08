from __future__ import annotations

import json
import threading
from datetime import datetime, timezone

from seq_bioflow_parser.bio_pipeline_fsm.contracts import (
    FsmFaultCode,
    PipelineStepFrame,
    StepFaultEvent,
)
from seq_bioflow_parser.runsheet_wal_catalog.contracts import QuarantineLogRecord
from seq_bioflow_parser.runsheet_wal_catalog.service import RunsheetWalCatalog
from seq_bioflow_parser.tainted_step_jail.contracts import (
    QuarantineCategory,
    QuarantineTicket,
    SessionJailSummary,
)


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def _classify_fsm_fault(code: FsmFaultCode) -> QuarantineCategory:
    if code in (FsmFaultCode.ILLEGAL_STAGE_TRANSITION, FsmFaultCode.MISSING_OR_INVALID_STAGE):
        return QuarantineCategory.STAGE_VIOLATION
    return QuarantineCategory.SYNTAX_OR_TRUNCATION


class TaintedStepJail:
    """Quarantine manager isolating syntax faults, contaminated samples, and stale frames."""

    def __init__(self, catalog: RunsheetWalCatalog) -> None:
        self._catalog = catalog
        self._lock = threading.RLock()
        self._seq_by_session: dict[str, int] = {}
        self._tickets_by_session: dict[str, list[QuarantineTicket]] = {}

    def quarantine_fsm_fault(
        self,
        session_id: str,
        fault: StepFaultEvent,
        catalog_revision: int,
    ) -> QuarantineTicket:
        category = _classify_fsm_fault(fault.fault_code)
        return self._store_ticket(
            session_id=session_id,
            step_seq=fault.step_seq,
            step_name=fault.step_name,
            category=category,
            reason_code=fault.fault_code.value,
            detail=fault.detail,
            byte_offset=fault.byte_offset,
            raw_excerpt=fault.raw_excerpt[:220],
            catalog_revision=catalog_revision,
            skipped_tokens=fault.skipped_tokens,
            all_violation_codes=(fault.fault_code.value,),
        )

    def quarantine_rejected_frame(
        self,
        session_id: str,
        frame: PipelineStepFrame,
        reason_code: str,
        detail: str,
        catalog_revision: int,
        category: QuarantineCategory,
        all_violation_codes: tuple[str, ...] = (),
    ) -> QuarantineTicket:
        excerpt = json.dumps(
            {"stage": frame.stage.value, "sample_id": frame.fields.get("sample_id"), "fields": frame.fields},
            ensure_ascii=False,
        )[:220]
        return self._store_ticket(
            session_id=session_id,
            step_seq=frame.step_seq,
            step_name=frame.step_name,
            category=category,
            reason_code=reason_code,
            detail=detail,
            byte_offset=frame.start_byte_offset,
            raw_excerpt=excerpt,
            catalog_revision=catalog_revision,
            skipped_tokens=0,
            all_violation_codes=all_violation_codes or (reason_code,),
        )

    def quarantine_stale_batch(
        self,
        session_id: str,
        frames: list[PipelineStepFrame],
        bound_revision: int,
        active_revision: int,
    ) -> list[QuarantineTicket]:
        tickets: list[QuarantineTicket] = []
        for frame in frames:
            tickets.append(
                self.quarantine_rejected_frame(
                    session_id=session_id,
                    frame=frame,
                    reason_code="VERSION_FENCED",
                    detail=(
                        f"Uncommitted step isolated after catalog revision changed "
                        f"from {bound_revision} to {active_revision}"
                    ),
                    catalog_revision=bound_revision,
                    category=QuarantineCategory.VERSION_FENCED,
                    all_violation_codes=("VERSION_MISMATCH",),
                )
            )
        return tickets

    def session_summary(self, session_id: str) -> SessionJailSummary:
        with self._lock:
            tickets = tuple(self._tickets_by_session.get(session_id, ()))
        counts: dict[str, int] = {}
        skipped = 0
        for ticket in tickets:
            key = ticket.category.value
            counts[key] = counts.get(key, 0) + 1
            skipped += ticket.skipped_tokens
        return SessionJailSummary(
            session_id=session_id,
            total_quarantined=len(tickets),
            total_skipped_tokens=skipped,
            by_category=counts,
            tickets=tickets,
        )

    def list_tickets(
        self, session_id: str | None = None, limit: int = 200
    ) -> list[QuarantineTicket]:
        with self._lock:
            if session_id is not None:
                return list(self._tickets_by_session.get(session_id, ()))[:limit]
            merged: list[QuarantineTicket] = []
            for items in self._tickets_by_session.values():
                merged.extend(items)
            return merged[:limit]

    def replay_persisted(
        self, session_id: str | None = None, limit: int = 200
    ) -> list[QuarantineLogRecord]:
        return self._catalog.list_quarantine_entries(session_id=session_id, limit=limit)

    def _store_ticket(
        self,
        session_id: str,
        step_seq: int,
        step_name: str,
        category: QuarantineCategory,
        reason_code: str,
        detail: str,
        byte_offset: int,
        raw_excerpt: str,
        catalog_revision: int,
        skipped_tokens: int,
        all_violation_codes: tuple[str, ...],
    ) -> QuarantineTicket:
        with self._lock:
            seq = self._seq_by_session.get(session_id, 0) + 1
            self._seq_by_session[session_id] = seq
            qid = f"Q-{session_id}-{seq:04d}"
            ticket = QuarantineTicket(
                quarantine_id=qid,
                session_id=session_id,
                step_seq=step_seq,
                step_name=step_name,
                category=category,
                reason_code=reason_code,
                detail=detail,
                byte_offset=byte_offset,
                raw_excerpt=raw_excerpt,
                catalog_revision=catalog_revision,
                skipped_tokens=skipped_tokens,
                all_violation_codes=all_violation_codes,
            )
            self._tickets_by_session.setdefault(session_id, []).append(ticket)

        self._catalog.record_quarantine(
            QuarantineLogRecord(
                quarantine_id=ticket.quarantine_id,
                session_id=ticket.session_id,
                step_name=ticket.step_name,
                reason_code=ticket.reason_code,
                detail=ticket.detail,
                byte_offset=ticket.byte_offset,
                raw_excerpt=ticket.raw_excerpt,
                catalog_revision=ticket.catalog_revision,
                created_at=_utc_now(),
                extra={
                    "category": ticket.category.value,
                    "step_seq": ticket.step_seq,
                    "skipped_tokens": ticket.skipped_tokens,
                    "all_violation_codes": list(ticket.all_violation_codes),
                },
            )
        )
        return ticket
