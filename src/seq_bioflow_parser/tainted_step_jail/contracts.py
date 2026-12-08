from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class QuarantineCategory(str, Enum):
    SYNTAX_OR_TRUNCATION = "SYNTAX_OR_TRUNCATION"
    STAGE_VIOLATION = "STAGE_VIOLATION"
    CONTAMINATION_OR_BARCODE = "CONTAMINATION_OR_BARCODE"
    BARCODE_END_MISSING = "BARCODE_END_MISSING"
    TOOL_POLICY = "TOOL_POLICY"
    VERSION_FENCED = "VERSION_FENCED"
    IDEMPOTENCY_CONFLICT = "IDEMPOTENCY_CONFLICT"


@dataclass(frozen=True, slots=True)
class QuarantineTicket:
    quarantine_id: str
    session_id: str
    step_seq: int
    step_name: str
    category: QuarantineCategory
    reason_code: str
    detail: str
    byte_offset: int
    raw_excerpt: str
    catalog_revision: int
    skipped_tokens: int = 0
    all_violation_codes: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return {
            "quarantine_id": self.quarantine_id,
            "session_id": self.session_id,
            "step_seq": self.step_seq,
            "step_name": self.step_name,
            "category": self.category.value,
            "reason_code": self.reason_code,
            "detail": self.detail,
            "byte_offset": self.byte_offset,
            "raw_excerpt": self.raw_excerpt,
            "catalog_revision": self.catalog_revision,
            "skipped_tokens": self.skipped_tokens,
            "all_violation_codes": list(self.all_violation_codes),
        }


@dataclass(frozen=True, slots=True)
class SessionJailSummary:
    session_id: str
    total_quarantined: int
    total_skipped_tokens: int
    by_category: dict[str, int]
    tickets: tuple[QuarantineTicket, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "session_id": self.session_id,
            "total_quarantined": self.total_quarantined,
            "total_skipped_tokens": self.total_skipped_tokens,
            "by_category": dict(self.by_category),
            "tickets": [t.to_dict() for t in self.tickets],
        }
