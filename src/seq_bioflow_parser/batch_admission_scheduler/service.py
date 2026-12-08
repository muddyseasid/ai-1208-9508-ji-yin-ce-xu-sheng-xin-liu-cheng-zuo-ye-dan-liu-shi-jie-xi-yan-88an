"""Concurrent batch admission scheduler.

The ingress streaming gateway may deliver a sequencing batch whose samples
report only one end of the dual index while a later batch is already queued
for lane scheduling. This scheduler arbitrates who gets released first using
two explicit, testable signals:

1. **Conflict risk** — releasing a partially-reported sample can later block
   another sample whose missing end turns out to collide (exact match or
   reverse-complement / crossed orientation on the same lane).
2. **Waiting cost** — how long the request has waited, how many requests are
   queued behind it, and how many of those would be cascaded into waiting.

A request with a concrete barcode conflict is always quarantined regardless
of wait cost. Conflict-free partial requests keep waiting until their missing
end arrives (or the run is sealed), while the scheduler fairly drains the
queue by release score. All state is guarded by a re-entrant lock so feed and
seal calls from multiple HTTP worker threads stay serializable.
"""

from __future__ import annotations

import threading
import time
from dataclasses import dataclass

from seq_bioflow_parser.batch_admission_scheduler.contracts import (
    AdmissionDecision,
    AdmissionRequest,
    AdmissionState,
    BatchArbitrationResult,
    BlockingReason,
    WaitCost,
)
from seq_bioflow_parser.contamination_shield.barcode_orientation import (
    IndexedBarcode,
    LaneBarcodeIndex,
    end_orientation_match,
)


@dataclass(frozen=True, slots=True)
class SchedulerWeights:
    """Tunable weights for the risk-vs-wait release score."""

    wait_seconds_weight: float = 10.0
    queue_depth_weight: float = 1.0
    cascade_weight: float = 2.0
    # Partial dual-index requests carry a fixed conflict-risk premium so that,
    # all else equal, a fully-reported request releases before a partial one.
    partial_risk_premium: float = 5.0


class BatchAdmissionScheduler:
    """Stateful arbiter for partially-reported concurrent sequencing batches."""

    def __init__(self, weights: SchedulerWeights | None = None) -> None:
        self._weights = weights or SchedulerWeights()
        self._lock = threading.RLock()
        self._counter = 0
        # Ordered arrival queue of every request still awaiting a verdict.
        self._waiting: list[AdmissionRequest] = []
        self._decisions: dict[str, AdmissionDecision] = {}
        # Exact-orientation index of every released (admitted) sample.
        self._admitted_index = LaneBarcodeIndex()
        # Waiting requests partitioned by lane for collision fan-out checks.
        self._waiting_by_lane: dict[int, list[AdmissionRequest]] = {}

    # ------------------------------------------------------------------ ingress
    def register(
        self,
        batch_id: str,
        lane: int,
        sample_id: str,
        i7_index: str,
        i5_index: str,
    ) -> AdmissionRequest:
        """Assign a monotonic arrival sequence and enqueue one sample claim."""
        with self._lock:
            self._counter += 1
            request = AdmissionRequest(
                request_id=f"REQ-{self._counter:06d}",
                batch_id=batch_id,
                lane=lane,
                sample_id=sample_id,
                i7_index=(i7_index or "").strip().upper(),
                i5_index=(i5_index or "").strip().upper(),
                arrival_seq=self._counter,
            )
            self._waiting.append(request)
            self._waiting_by_lane.setdefault(lane, []).append(request)
            return request

    def arbitrate_batch(self, batch_id: str) -> BatchArbitrationResult:
        """Evaluate every request belonging to ``batch_id`` and drain fair wins.

        Newly arrived requests are scored against both the already-admitted
        index and the waiting queue; any request that can be safely released
        immediately is admitted, conflicting ones quarantined, and the rest
        retained for a later batch or for seal-time finalization.
        """
        with self._lock:
            decisions: list[AdmissionDecision] = []
            for request in [r for r in self._waiting if r.batch_id == batch_id]:
                decisions.append(self._evaluate(request))
            # Releasing one request may unblock a later waiting request, so run
            # a fair drain pass over the whole queue after the batch verdicts.
            decisions.extend(self._drain_ready_queue())
            return self._build_result(batch_id, decisions)

    def seal_pending(self) -> BatchArbitrationResult:
        """Finalize at run seal: any request still missing an end is isolated.

        Complete dual-index requests that never saw a conflict get one last
        drain attempt; partial ones are quarantined with ``PARTIAL_DUAL_INDEX``.
        """
        with self._lock:
            decisions: list[AdmissionDecision] = []
            for request in list(self._waiting):
                if request.complete_dual_index:
                    decisions.append(self._evaluate(request))
                else:
                    decisions.append(self._quarantine_partial(request))
            decisions.extend(self._drain_ready_queue())
            sealed = BatchArbitrationResult(
                batch_id="__seal__",
                decisions=tuple(decisions),
                released_request_ids=tuple(
                    d.request.request_id
                    for d in decisions
                    if d.state == AdmissionState.ADMITTED
                ),
                quarantined_request_ids=tuple(
                    d.request.request_id
                    for d in decisions
                    if d.state == AdmissionState.QUARANTINED
                ),
                still_waiting_request_ids=tuple(r.request_id for r in self._waiting),
            )
            return sealed

    # ------------------------------------------------------------------- queries
    def waiting_requests(self, lane: int | None = None) -> tuple[AdmissionRequest, ...]:
        with self._lock:
            if lane is None:
                return tuple(self._waiting)
            return tuple(self._waiting_by_lane.get(lane, ()))

    def decision(self, request_id: str) -> AdmissionDecision | None:
        with self._lock:
            return self._decisions.get(request_id)

    def admitted_index(self) -> LaneBarcodeIndex:
        return self._admitted_index

    # ------------------------------------------------------------------ internals
    def _evaluate(self, request: AdmissionRequest) -> AdmissionDecision:
        risk = self._conflict_risk(request)
        wait_cost = self._wait_cost(request)
        release_score = wait_cost.score(
            self._weights.wait_seconds_weight,
            self._weights.queue_depth_weight,
            self._weights.cascade_weight,
        ) - risk

        if not request.complete_dual_index:
            decision = AdmissionDecision(
                request=request,
                state=AdmissionState.WAITING,
                reason=BlockingReason.PARTIAL_DUAL_INDEX,
                risk_score=risk,
                wait_cost=wait_cost,
                release_score=release_score,
                detail=(
                    f"Sample '{request.sample_id}' reports only "
                    f"{'+'.join(request.reported_ends)} end; holding until the missing end arrives"
                ),
            )
            self._decisions[request.request_id] = decision
            return decision

        collision = self._admitted_index.probe(request.lane, request.i7_index, request.i5_index)
        if collision is not None:
            return self._quarantine_conflict(
                request, collision.holder, collision.orientation, risk, wait_cost
            )

        for other in self._waiting_by_lane.get(request.lane, []):
            if other.request_id == request.request_id or not other.complete_dual_index:
                continue
            orientation = self._orientation_between(request, other)
            if orientation is not None:
                return self._quarantine_conflict(request, other, orientation, risk, wait_cost)

        return self._admit(request, risk, wait_cost, release_score)

    def _admit(
        self,
        request: AdmissionRequest,
        risk: float,
        wait_cost: WaitCost,
        release_score: float,
    ) -> AdmissionDecision:
        self._admitted_index.add(
            IndexedBarcode(
                run_id=request.batch_id,
                lane=request.lane,
                sample_id=request.sample_id,
                i7_index=request.i7_index,
                i5_index=request.i5_index,
                session_id=request.request_id,
            )
        )
        self._remove_waiting(request)
        decision = AdmissionDecision(
            request=request,
            state=AdmissionState.ADMITTED,
            reason=BlockingReason.NONE,
            risk_score=risk,
            wait_cost=wait_cost,
            release_score=release_score,
            detail="Dual-index pair released for lane scheduling",
        )
        self._decisions[request.request_id] = decision
        return decision

    def _quarantine_conflict(
        self,
        request: AdmissionRequest,
        holder: AdmissionRequest | IndexedBarcode,
        orientation: str,
        risk: float,
        wait_cost: WaitCost,
    ) -> AdmissionDecision:
        holder_id = holder.request_id if isinstance(holder, AdmissionRequest) else holder.session_id
        holder_sample = holder.sample_id
        self._remove_waiting(request)
        decision = AdmissionDecision(
            request=request,
            state=AdmissionState.QUARANTINED,
            reason=BlockingReason.BARCODE_CONFLICT,
            risk_score=risk,
            wait_cost=wait_cost,
            release_score=wait_cost.score(
                self._weights.wait_seconds_weight,
                self._weights.queue_depth_weight,
                self._weights.cascade_weight,
            )
            - risk,
            conflicting_request_id=holder_id,
            conflict_orientation=orientation,
            detail=(
                f"Lane {request.lane} barcode of '{request.sample_id}' "
                f"matches '{holder_sample}' via {orientation}; samples cannot share the lane"
            ),
        )
        self._decisions[request.request_id] = decision
        return decision

    def _quarantine_partial(self, request: AdmissionRequest) -> AdmissionDecision:
        risk = self._conflict_risk(request)
        wait_cost = self._wait_cost(request)
        self._remove_waiting(request)
        decision = AdmissionDecision(
            request=request,
            state=AdmissionState.QUARANTINED,
            reason=BlockingReason.PARTIAL_DUAL_INDEX,
            risk_score=risk,
            wait_cost=wait_cost,
            release_score=0.0,
            detail=(
                f"Run sealed with sample '{request.sample_id}' missing a barcode end "
                f"(reported: {', '.join(request.reported_ends) or 'none'}); isolated per seal rule"
            ),
        )
        self._decisions[request.request_id] = decision
        return decision

    def _drain_ready_queue(self) -> list[AdmissionDecision]:
        """Release conflict-free complete requests in descending release score.

        Each pass scores the currently waiting complete requests; the top
        scorer is evaluated (admitted, quarantined on conflict, or left
        waiting). Partial requests never block this loop because they are not
        candidates, and every pass removes at least one request or terminates.
        """
        decisions: list[AdmissionDecision] = []
        while True:
            candidates = [r for r in self._waiting if r.complete_dual_index]
            if not candidates:
                break
            scored = [(self._release_score(r), r) for r in candidates]
            scored.sort(key=lambda item: (-item[0], item[1].arrival_seq))
            request = scored[0][1]
            decision = self._evaluate(request)
            if decision.state == AdmissionState.WAITING:
                break
            decisions.append(decision)
        return decisions

    def _release_score(self, request: AdmissionRequest) -> float:
        return self._wait_cost(request).score(
            self._weights.wait_seconds_weight,
            self._weights.queue_depth_weight,
            self._weights.cascade_weight,
        ) - self._conflict_risk(request)

    def _conflict_risk(self, request: AdmissionRequest) -> float:
        """Bounded [0, 1+] risk: partial pairs carry the premium, conflicts 1."""
        if not request.complete_dual_index:
            # The premium grows with the number of same-lane waiters that the
            # missing end could potentially collide with.
            peers = max(0, len(self._waiting_by_lane.get(request.lane, ())) - 1)
            return self._weights.partial_risk_premium + 0.1 * peers
        collision = self._admitted_index.probe(request.lane, request.i7_index, request.i5_index)
        if collision is not None:
            return 1.0
        for other in self._waiting_by_lane.get(request.lane, ()):
            if other.request_id != request.request_id and self._orientation_between(request, other):
                return 1.0
        return 0.0

    def _wait_cost(self, request: AdmissionRequest) -> WaitCost:
        lane_queue = self._waiting_by_lane.get(request.lane, ())
        queued_ahead = sum(1 for r in lane_queue if r.arrival_seq < request.arrival_seq)
        blocked_descendants = sum(
            1
            for r in lane_queue
            if r.arrival_seq > request.arrival_seq and not r.complete_dual_index
        )
        return WaitCost(
            wait_seconds=max(0.0, time.perf_counter() - request.enqueued_at),
            queued_ahead=queued_ahead,
            blocked_descendants=blocked_descendants,
        )

    def _orientation_between(
        self, request: AdmissionRequest, other: AdmissionRequest
    ) -> str | None:
        if other.lane != request.lane or not other.complete_dual_index:
            return None
        match = end_orientation_match(
            request.i7_index, request.i5_index, other.i7_index, other.i5_index
        )
        if match is None:
            return None
        end_of_request, end_label = match
        return f"{end_of_request}~{end_label}"

    def _remove_waiting(self, request: AdmissionRequest) -> None:
        if request in self._waiting:
            self._waiting.remove(request)
        lane_queue = self._waiting_by_lane.get(request.lane)
        if lane_queue and request in lane_queue:
            lane_queue.remove(request)

    def _build_result(
        self, batch_id: str, decisions: list[AdmissionDecision]
    ) -> BatchArbitrationResult:
        return BatchArbitrationResult(
            batch_id=batch_id,
            decisions=tuple(decisions),
            released_request_ids=tuple(
                d.request.request_id for d in decisions if d.state == AdmissionState.ADMITTED
            ),
            quarantined_request_ids=tuple(
                d.request.request_id for d in decisions if d.state == AdmissionState.QUARANTINED
            ),
            still_waiting_request_ids=tuple(r.request_id for r in self._waiting),
        )
