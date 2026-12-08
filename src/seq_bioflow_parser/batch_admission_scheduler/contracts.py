"""Contracts for the concurrent sequencing-batch admission scheduler."""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from enum import Enum


class AdmissionState(str, Enum):
    """Lifecycle of an admission request inside the scheduler."""

    WAITING = "WAITING"
    ADMITTED = "ADMITTED"
    QUARANTINED = "QUARANTINED"


class BlockingReason(str, Enum):
    """Why an admission request cannot be released yet."""

    PARTIAL_DUAL_INDEX = "PARTIAL_DUAL_INDEX"
    BARCODE_CONFLICT = "BARCODE_CONFLICT"
    NONE = "NONE"


@dataclass(frozen=True, slots=True)
class AdmissionRequest:
    """One sample's admission claim, possibly carrying only one barcode end.

    ``arrival_seq`` is the monotonic order assigned by the ingress gateway;
    ``enqueued_at`` is the perf-counter timestamp used for wait-cost scoring.
    """

    request_id: str
    batch_id: str
    lane: int
    sample_id: str
    i7_index: str
    i5_index: str
    arrival_seq: int
    enqueued_at: float = field(default_factory=time.perf_counter)

    @property
    def complete_dual_index(self) -> bool:
        return bool(self.i7_index) and bool(self.i5_index)

    @property
    def reported_ends(self) -> tuple[str, ...]:
        ends: list[str] = []
        if self.i7_index:
            ends.append("i7")
        if self.i5_index:
            ends.append("i5")
        return tuple(ends)

    def to_dict(self) -> dict[str, object]:
        return {
            "request_id": self.request_id,
            "batch_id": self.batch_id,
            "lane": self.lane,
            "sample_id": self.sample_id,
            "i7_index": self.i7_index,
            "i5_index": self.i5_index,
            "arrival_seq": self.arrival_seq,
            "complete_dual_index": self.complete_dual_index,
            "reported_ends": list(self.reported_ends),
        }


@dataclass(frozen=True, slots=True)
class WaitCost:
    """Decomposed waiting-cost components feeding the release score."""

    wait_seconds: float
    queued_ahead: int
    blocked_descendants: int

    def score(self, wait_weight: float, queue_weight: float, cascade_weight: float) -> float:
        return (
            wait_weight * self.wait_seconds
            + queue_weight * self.queued_ahead
            + cascade_weight * self.blocked_descendants
        )

    def to_dict(self) -> dict[str, object]:
        return {
            "wait_seconds": round(self.wait_seconds, 6),
            "queued_ahead": self.queued_ahead,
            "blocked_descendants": self.blocked_descendants,
        }


@dataclass(frozen=True, slots=True)
class AdmissionDecision:
    """The scheduler's verdict for a single request."""

    request: AdmissionRequest
    state: AdmissionState
    reason: BlockingReason
    risk_score: float
    wait_cost: WaitCost
    release_score: float
    conflicting_request_id: str | None = None
    conflict_orientation: str | None = None
    detail: str = ""

    def to_dict(self) -> dict[str, object]:
        return {
            "request": self.request.to_dict(),
            "state": self.state.value,
            "reason": self.reason.value,
            "risk_score": round(self.risk_score, 6),
            "wait_cost": self.wait_cost.to_dict(),
            "release_score": round(self.release_score, 6),
            "conflicting_request_id": self.conflicting_request_id,
            "conflict_orientation": self.conflict_orientation,
            "detail": self.detail,
        }


@dataclass(frozen=True, slots=True)
class BatchArbitrationResult:
    """Outcome of arbitrating one arriving batch against the waiting queue."""

    batch_id: str
    decisions: tuple[AdmissionDecision, ...]
    released_request_ids: tuple[str, ...]
    quarantined_request_ids: tuple[str, ...]
    still_waiting_request_ids: tuple[str, ...]

    def to_dict(self) -> dict[str, object]:
        return {
            "batch_id": self.batch_id,
            "decisions": [d.to_dict() for d in self.decisions],
            "released_request_ids": list(self.released_request_ids),
            "quarantined_request_ids": list(self.quarantined_request_ids),
            "released_count": len(self.released_request_ids),
            "quarantined_count": len(self.quarantined_request_ids),
            "waiting_count": len(self.still_waiting_request_ids),
        }
