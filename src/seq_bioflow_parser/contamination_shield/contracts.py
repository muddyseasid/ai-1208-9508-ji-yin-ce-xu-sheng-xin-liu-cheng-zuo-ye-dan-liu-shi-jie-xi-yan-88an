from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class ViolationCode(str, Enum):
    VERSION_MISMATCH = "VERSION_MISMATCH"
    BARCODE_COLLISION = "BARCODE_COLLISION"
    BARCODE_END_MISSING = "BARCODE_END_MISSING"
    CONTAMINATION_EXCEEDED = "CONTAMINATION_EXCEEDED"
    TOOL_POLICY_VIOLATION = "TOOL_POLICY_VIOLATION"
    PHRED_Q30_LOW = "PHRED_Q30_LOW"


RULE_PRIORITY_RANK: dict[ViolationCode, int] = {
    ViolationCode.VERSION_MISMATCH: 100,
    ViolationCode.BARCODE_COLLISION: 90,
    ViolationCode.BARCODE_END_MISSING: 85,
    ViolationCode.CONTAMINATION_EXCEEDED: 80,
    ViolationCode.TOOL_POLICY_VIOLATION: 70,
    ViolationCode.PHRED_Q30_LOW: 60,
}


@dataclass(frozen=True, slots=True)
class RuleViolation:
    code: ViolationCode
    priority: int
    detail: str
    evidence: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "code": self.code.value,
            "priority": self.priority,
            "detail": self.detail,
            "evidence": dict(self.evidence),
        }


@dataclass(frozen=True, slots=True)
class BarcodeCandidate:
    run_id: str
    lane: int
    sample_id: str
    i7_index: str
    i5_index: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "lane": self.lane,
            "sample_id": self.sample_id,
            "i7_index": self.i7_index,
            "i5_index": self.i5_index,
        }


@dataclass(frozen=True, slots=True)
class ShieldVerdict:
    allowed: bool
    primary_reason: ViolationCode | None
    violations: tuple[RuleViolation, ...]
    checked_genome_version: str
    checked_revision: int
    min_observed_hamming: int | None
    barcode_candidate: BarcodeCandidate | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "allowed": self.allowed,
            "primary_reason": self.primary_reason.value if self.primary_reason else None,
            "violations": [v.to_dict() for v in self.violations],
            "checked_genome_version": self.checked_genome_version,
            "checked_revision": self.checked_revision,
            "min_observed_hamming": self.min_observed_hamming,
            "barcode_candidate": self.barcode_candidate.to_dict() if self.barcode_candidate else None,
        }
