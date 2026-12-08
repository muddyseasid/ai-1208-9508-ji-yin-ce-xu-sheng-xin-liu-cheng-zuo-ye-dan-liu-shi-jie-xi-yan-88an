from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any

from seq_bioflow_parser.runsheet_wal_catalog.contracts import CommittedStepRecord
from seq_bioflow_parser.tainted_step_jail.contracts import QuarantineTicket


class ArbiterDisposition(str, Enum):
    EARLY_EMITTED = "EARLY_EMITTED"
    BUFFERED_PENDING = "BUFFERED_PENDING"
    COMMITTED = "COMMITTED"
    REPLAYED_IDEMPOTENT = "REPLAYED_IDEMPOTENT"
    QUARANTINED = "QUARANTINED"
    FENCED_STALE = "FENCED_STALE"


@dataclass(frozen=True, slots=True)
class EarlyEmitEvent:
    session_id: str
    run_id: str
    step_seq: int
    step_name: str
    stage: str
    sample_id: str
    catalog_revision: int
    genome_version: str
    summary_fields: dict[str, Any]
    tool_calls: tuple[dict[str, Any], ...]
    payload_digest: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "session_id": self.session_id,
            "run_id": self.run_id,
            "step_seq": self.step_seq,
            "step_name": self.step_name,
            "stage": self.stage,
            "sample_id": self.sample_id,
            "catalog_revision": self.catalog_revision,
            "genome_version": self.genome_version,
            "summary_fields": dict(self.summary_fields),
            "tool_calls": [dict(tc) for tc in self.tool_calls],
            "payload_digest": self.payload_digest,
        }


@dataclass(frozen=True, slots=True)
class StepArbitrationOutcome:
    disposition: ArbiterDisposition
    step_seq: int
    step_name: str
    stage: str
    idempotency_key: str = ""
    early_event: EarlyEmitEvent | None = None
    committed_record: CommittedStepRecord | None = None
    quarantine_ticket: QuarantineTicket | None = None
    primary_violation: str | None = None
    all_violations: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        data: dict[str, Any] = {
            "disposition": self.disposition.value,
            "step_seq": self.step_seq,
            "step_name": self.step_name,
            "stage": self.stage,
            "idempotency_key": self.idempotency_key,
            "primary_violation": self.primary_violation,
            "all_violations": list(self.all_violations),
        }
        if self.early_event is not None:
            data["early_event"] = self.early_event.to_dict()
        if self.committed_record is not None:
            data["committed_record"] = self.committed_record.to_dict()
        if self.quarantine_ticket is not None:
            data["quarantine_ticket"] = self.quarantine_ticket.to_dict()
        return data


@dataclass(frozen=True, slots=True)
class SessionCommitReport:
    session_id: str
    run_id: str
    bound_revision: int
    active_revision: int
    fenced_stale: bool
    early_emitted_count: int
    committed_count: int
    replayed_count: int
    quarantined_count: int
    outcomes: tuple[StepArbitrationOutcome, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "session_id": self.session_id,
            "run_id": self.run_id,
            "bound_revision": self.bound_revision,
            "active_revision": self.active_revision,
            "fenced_stale": self.fenced_stale,
            "early_emitted_count": self.early_emitted_count,
            "committed_count": self.committed_count,
            "replayed_count": self.replayed_count,
            "quarantined_count": self.quarantined_count,
            "outcomes": [o.to_dict() for o in self.outcomes],
        }
