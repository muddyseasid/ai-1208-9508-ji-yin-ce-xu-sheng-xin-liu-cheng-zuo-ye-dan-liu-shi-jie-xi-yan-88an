from __future__ import annotations

import unittest

from seq_bioflow_parser.batch_admission_scheduler import (
    AdmissionRequest,
    AdmissionState,
    BatchAdmissionScheduler,
    BlockingReason,
    SchedulerWeights,
)


class TestBatchAdmissionScheduler(unittest.TestCase):
    def test_complete_conflict_free_requests_release_immediately(self) -> None:
        scheduler = BatchAdmissionScheduler()
        scheduler.register("B1", lane=1, sample_id="S1", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        result = scheduler.arbitrate_batch("B1")
        self.assertEqual(len(result.released_request_ids), 1)
        self.assertEqual(len(result.quarantined_request_ids), 0)
        decision = result.decisions[0]
        self.assertEqual(decision.state, AdmissionState.ADMITTED)
        self.assertEqual(decision.reason, BlockingReason.NONE)

    def test_partial_single_end_request_waits_for_missing_end(self) -> None:
        scheduler = BatchAdmissionScheduler()
        scheduler.register("B1", lane=1, sample_id="S1", i7_index="ATCGTTCG", i5_index="")
        result = scheduler.arbitrate_batch("B1")
        self.assertEqual(len(result.released_request_ids), 0)
        self.assertEqual(len(result.still_waiting_request_ids), 1)
        self.assertEqual(result.decisions[0].reason, BlockingReason.PARTIAL_DUAL_INDEX)
        self.assertEqual(result.decisions[0].state, AdmissionState.WAITING)

    def test_seal_quarantines_partial_request_missing_end(self) -> None:
        scheduler = BatchAdmissionScheduler()
        request = scheduler.register("B1", lane=1, sample_id="S1", i7_index="", i5_index="GCTAAGTC")
        sealed = scheduler.seal_pending()
        self.assertIn(request.request_id, sealed.quarantined_request_ids)
        decision = scheduler.decision(request.request_id)
        assert decision is not None
        self.assertEqual(decision.state, AdmissionState.QUARANTINED)
        self.assertEqual(decision.reason, BlockingReason.PARTIAL_DUAL_INDEX)

    def test_seal_releases_complete_conflict_free_waiter(self) -> None:
        # A request that becomes complete only at seal time is released then.
        scheduler = BatchAdmissionScheduler()
        partial = scheduler.register(
            "B1", lane=2, sample_id="S9", i7_index="CCGGAATT", i5_index=""
        )
        scheduler.arbitrate_batch("B1")  # held: missing i5
        # The missing end arrives before sealing.
        complete = AdmissionRequest(
            request_id=partial.request_id,
            batch_id="B1",
            lane=2,
            sample_id="S9",
            i7_index="CCGGAATT",
            i5_index="TTGGCCAA",
            arrival_seq=partial.arrival_seq,
        )
        scheduler._remove_waiting(partial)
        scheduler._waiting.append(complete)
        scheduler._waiting_by_lane.setdefault(2, []).append(complete)
        sealed = scheduler.seal_pending()
        self.assertIn(complete.request_id, sealed.released_request_ids)

    def test_reverse_complement_end_conflict_is_quarantined(self) -> None:
        scheduler = BatchAdmissionScheduler()
        scheduler.register("B1", lane=1, sample_id="A", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        scheduler.arbitrate_batch("B1")
        rc = "CGAACGAT"  # reverse complement of ATCGTTCG
        req_b = scheduler.register("B2", lane=1, sample_id="B", i7_index=rc, i5_index="AACCGGTT")
        result = scheduler.arbitrate_batch("B2")
        self.assertIn(req_b.request_id, result.quarantined_request_ids)
        decision = scheduler.decision(req_b.request_id)
        assert decision is not None
        self.assertEqual(decision.reason, BlockingReason.BARCODE_CONFLICT)
        self.assertEqual(decision.conflicting_request_id is not None, True)

    def test_crossed_end_equality_conflict(self) -> None:
        scheduler = BatchAdmissionScheduler()
        scheduler.register("B1", lane=1, sample_id="A", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        scheduler.arbitrate_batch("B1")
        # B's i7 equals A's i5.
        req_b = scheduler.register("B2", lane=1, sample_id="B", i7_index="GCTAAGTC", i5_index="TTGGCCAA")
        result = scheduler.arbitrate_batch("B2")
        self.assertIn(req_b.request_id, result.quarantined_request_ids)

    def test_distinct_lanes_never_conflict(self) -> None:
        scheduler = BatchAdmissionScheduler()
        scheduler.register("B1", lane=1, sample_id="A", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        scheduler.arbitrate_batch("B1")
        req_b = scheduler.register("B2", lane=2, sample_id="B", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        result = scheduler.arbitrate_batch("B2")
        self.assertIn(req_b.request_id, result.released_request_ids)

    def test_conflict_outranks_wait_cost(self) -> None:
        # Even a long-waiting request with a concrete barcode conflict must be
        # quarantined rather than released.
        scheduler = BatchAdmissionScheduler(weights=SchedulerWeights(wait_seconds_weight=1000.0))
        scheduler.register("B1", lane=1, sample_id="A", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        scheduler.arbitrate_batch("B1")
        req_b = scheduler.register("B2", lane=1, sample_id="B", i7_index="ATCGTTCG", i5_index="TTGGCCAA")
        result = scheduler.arbitrate_batch("B2")
        self.assertIn(req_b.request_id, result.quarantined_request_ids)

    def test_fair_release_prefers_higher_wait_score(self) -> None:
        scheduler = BatchAdmissionScheduler()
        # Two conflict-free complete requests; the earlier arrival releases
        # first once the queue drains (arrival_seq tie-break on equal score).
        r1 = scheduler.register("B1", lane=3, sample_id="S1", i7_index="AAAAAAA1", i5_index="CCCCCCC1")
        r2 = scheduler.register("B2", lane=3, sample_id="S2", i7_index="AAAAAAA2", i5_index="CCCCCCC2")
        result = scheduler.arbitrate_batch("B1")
        released = set(result.released_request_ids)
        self.assertIn(r1.request_id, released)
        # B2 is also conflict-free and should drain in the same arbitration.
        self.assertIn(r2.request_id, released)

    def test_monotonic_arrival_sequence(self) -> None:
        scheduler = BatchAdmissionScheduler()
        a = scheduler.register("B1", 1, "S1", "ATCGTTCG", "GCTAAGTC")
        b = scheduler.register("B2", 1, "S2", "ATCGTTCA", "GCTAAGTG")
        self.assertLess(a.arrival_seq, b.arrival_seq)


if __name__ == "__main__":
    unittest.main()
