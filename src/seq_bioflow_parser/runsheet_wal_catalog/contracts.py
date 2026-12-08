from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any


class CatalogError(Exception):
    """Base error for runsheet WAL catalog operations."""


class OptimisticLockError(CatalogError):
    """Raised when a catalog update or commit observes a stale revision."""

    def __init__(self, expected_revision: int, actual_revision: int, context: str = "") -> None:
        self.expected_revision = expected_revision
        self.actual_revision = actual_revision
        detail = f" ({context})" if context else ""
        super().__init__(
            f"Catalog revision conflict{detail}: expected {expected_revision}, active is {actual_revision}"
        )


class IdempotencyConflictError(CatalogError):
    """Raised when an idempotency key is reused with a different payload digest."""

    def __init__(self, idempotency_key: str, existing_digest: str, incoming_digest: str) -> None:
        self.idempotency_key = idempotency_key
        self.existing_digest = existing_digest
        self.incoming_digest = incoming_digest
        super().__init__(
            f"Idempotency key {idempotency_key} digest mismatch: "
            f"stored={existing_digest[:12]}, incoming={incoming_digest[:12]}"
        )


class VersionNotFoundError(CatalogError):
    """Raised when a requested catalog revision does not exist."""


@dataclass(frozen=True, slots=True)
class CatalogPolicySnapshot:
    revision: int
    genome_version: str
    index_checksum: str
    min_hamming_distance: int
    max_contamination_rate: float
    max_chimerism_pct: float
    min_phred_q30: float
    ntc_max_reads: int
    allowed_tools: tuple[str, ...]
    readonly_tools: tuple[str, ...]
    created_at: str
    rollback_from: int | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "revision": self.revision,
            "genome_version": self.genome_version,
            "index_checksum": self.index_checksum,
            "min_hamming_distance": self.min_hamming_distance,
            "max_contamination_rate": self.max_contamination_rate,
            "max_chimerism_pct": self.max_chimerism_pct,
            "min_phred_q30": self.min_phred_q30,
            "ntc_max_reads": self.ntc_max_reads,
            "allowed_tools": list(self.allowed_tools),
            "readonly_tools": list(self.readonly_tools),
            "created_at": self.created_at,
            "rollback_from": self.rollback_from,
        }


@dataclass(frozen=True, slots=True)
class BarcodeRegistration:
    run_id: str
    lane: int
    sample_id: str
    i7_index: str
    i5_index: str
    catalog_revision: int
    session_id: str
    created_at: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "lane": self.lane,
            "sample_id": self.sample_id,
            "i7_index": self.i7_index,
            "i5_index": self.i5_index,
            "catalog_revision": self.catalog_revision,
            "session_id": self.session_id,
            "created_at": self.created_at,
        }


@dataclass(frozen=True, slots=True)
class SessionCheckpointRecord:
    session_id: str
    run_id: str
    bound_revision: int
    bound_genome_version: str
    bytes_consumed: int
    last_step_seq: int
    status: str
    updated_at: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "session_id": self.session_id,
            "run_id": self.run_id,
            "bound_revision": self.bound_revision,
            "bound_genome_version": self.bound_genome_version,
            "bytes_consumed": self.bytes_consumed,
            "last_step_seq": self.last_step_seq,
            "status": self.status,
            "updated_at": self.updated_at,
        }


@dataclass(frozen=True, slots=True)
class CommittedStepRecord:
    idempotency_key: str
    session_id: str
    run_id: str
    step_seq: int
    step_name: str
    stage: str
    sample_id: str
    genome_version: str
    catalog_revision: int
    payload_digest: str
    payload_json: str
    committed_at: str = ""
    replayed: bool = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "idempotency_key": self.idempotency_key,
            "session_id": self.session_id,
            "run_id": self.run_id,
            "step_seq": self.step_seq,
            "step_name": self.step_name,
            "stage": self.stage,
            "sample_id": self.sample_id,
            "genome_version": self.genome_version,
            "catalog_revision": self.catalog_revision,
            "payload_digest": self.payload_digest,
            "committed_at": self.committed_at,
            "replayed": self.replayed,
        }


@dataclass(frozen=True, slots=True)
class QuarantineLogRecord:
    quarantine_id: str
    session_id: str
    step_name: str
    reason_code: str
    detail: str
    byte_offset: int
    raw_excerpt: str
    catalog_revision: int
    created_at: str = ""
    extra: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "quarantine_id": self.quarantine_id,
            "session_id": self.session_id,
            "step_name": self.step_name,
            "reason_code": self.reason_code,
            "detail": self.detail,
            "byte_offset": self.byte_offset,
            "raw_excerpt": self.raw_excerpt,
            "catalog_revision": self.catalog_revision,
            "created_at": self.created_at,
            "extra": dict(self.extra),
        }
