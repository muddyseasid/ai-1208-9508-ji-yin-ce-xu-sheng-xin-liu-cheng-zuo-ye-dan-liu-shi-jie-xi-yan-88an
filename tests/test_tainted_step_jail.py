from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from seq_bioflow_parser.bio_pipeline_fsm import (
    FsmFaultCode,
    PipelineStage,
    PipelineStepFrame,
    StepFaultEvent,
)
from seq_bioflow_parser.runsheet_wal_catalog import RunsheetWalCatalog
from seq_bioflow_parser.tainted_step_jail import (
    QuarantineCategory,
    TaintedStepJail,
)


def _sample_frame(step_seq: int, step_name: str, sample_id: str) -> PipelineStepFrame:
    return PipelineStepFrame(
        step_seq=step_seq,
        step_name=step_name,
        stage=PipelineStage.ALIGN,
        start_byte_offset=step_seq * 100,
        start_line_no=step_seq * 5,
        fields={"sample_id": sample_id, "ref_genome": "GRCh38.p14"},
        tool_calls=(),
        payload_digest="a" * 64,
        max_depth_seen=1,
    )


class TestTaintedStepJail(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.catalog = RunsheetWalCatalog(Path(self._tmp.name) / "jail.db")
        self.jail = TaintedStepJail(self.catalog)

    def tearDown(self) -> None:
        self.catalog.close()
        self._tmp.cleanup()

    def test_fsm_fault_quarantined_and_persisted_to_wal_archive(self) -> None:
        fault = StepFaultEvent(
            step_seq=2,
            step_name="bad_jump",
            fault_code=FsmFaultCode.ILLEGAL_STAGE_TRANSITION,
            detail="Illegal stage transition: qc -> variant_call",
            byte_offset=144,
            line_no=11,
            raw_excerpt="stage: variant_call",
            skipped_tokens=3,
        )
        ticket = self.jail.quarantine_fsm_fault("sess-1", fault, catalog_revision=1)
        self.assertEqual(ticket.quarantine_id, "Q-sess-1-0001")
        self.assertEqual(ticket.category, QuarantineCategory.STAGE_VIOLATION)
        self.assertEqual(ticket.skipped_tokens, 3)

        persisted = self.jail.replay_persisted("sess-1")
        self.assertEqual(len(persisted), 1)
        self.assertEqual(persisted[0].reason_code, FsmFaultCode.ILLEGAL_STAGE_TRANSITION.value)

    def test_rejected_contamination_frame_preserves_all_violation_codes(self) -> None:
        frame = _sample_frame(3, "align_bad", "SMP-BAD")
        ticket = self.jail.quarantine_rejected_frame(
            session_id="sess-2",
            frame=frame,
            reason_code="BARCODE_COLLISION",
            detail="Hamming distance 1 < 2; contamination_rate 0.06 > 0.02",
            catalog_revision=1,
            category=QuarantineCategory.CONTAMINATION_OR_BARCODE,
            all_violation_codes=("BARCODE_COLLISION", "CONTAMINATION_EXCEEDED"),
        )
        self.assertEqual(
            ticket.all_violation_codes, ("BARCODE_COLLISION", "CONTAMINATION_EXCEEDED")
        )
        persisted = self.jail.replay_persisted("sess-2")
        self.assertEqual(
            persisted[0].extra["all_violation_codes"],
            ["BARCODE_COLLISION", "CONTAMINATION_EXCEEDED"],
        )

    def test_stale_batch_quarantine_tracks_revision_transition(self) -> None:
        frames = [_sample_frame(1, "s1", "SMP-1"), _sample_frame(2, "s2", "SMP-2")]
        tickets = self.jail.quarantine_stale_batch(
            session_id="sess-stale",
            frames=frames,
            bound_revision=2,
            active_revision=3,
        )
        self.assertEqual(len(tickets), 2)
        self.assertTrue(all(t.category == QuarantineCategory.VERSION_FENCED for t in tickets))
        self.assertIn("2 to 3", tickets[0].detail)

    def test_session_summary_aggregates_categories_and_skipped_tokens(self) -> None:
        f1 = StepFaultEvent(
            step_seq=1,
            step_name="trunc",
            fault_code=FsmFaultCode.TRUNCATED_EOF_FRAME,
            detail="truncated",
            byte_offset=10,
            line_no=2,
            skipped_tokens=4,
        )
        f2 = StepFaultEvent(
            step_seq=2,
            step_name="jump",
            fault_code=FsmFaultCode.ILLEGAL_STAGE_TRANSITION,
            detail="jump",
            byte_offset=50,
            line_no=8,
            skipped_tokens=2,
        )
        self.jail.quarantine_fsm_fault("sess-agg", f1, 1)
        self.jail.quarantine_fsm_fault("sess-agg", f2, 1)
        summary = self.jail.session_summary("sess-agg")
        self.assertEqual(summary.total_quarantined, 2)
        self.assertEqual(summary.total_skipped_tokens, 6)
        self.assertEqual(summary.by_category["SYNTAX_OR_TRUNCATION"], 1)
        self.assertEqual(summary.by_category["STAGE_VIOLATION"], 1)

    def test_quarantine_ids_monotonic_and_isolated_per_session(self) -> None:
        f = _sample_frame(1, "step_a", "SMP-A")
        t1 = self.jail.quarantine_rejected_frame(
            "sa", f, "TOOL_POLICY_VIOLATION", "bad tool", 1, QuarantineCategory.TOOL_POLICY
        )
        t2 = self.jail.quarantine_rejected_frame(
            "sa", f, "TOOL_POLICY_VIOLATION", "bad arg", 1, QuarantineCategory.TOOL_POLICY
        )
        tb = self.jail.quarantine_rejected_frame(
            "sb", f, "TOOL_POLICY_VIOLATION", "bad tool", 1, QuarantineCategory.TOOL_POLICY
        )
        self.assertEqual(t1.quarantine_id, "Q-sa-0001")
        self.assertEqual(t2.quarantine_id, "Q-sa-0002")
        self.assertEqual(tb.quarantine_id, "Q-sb-0001")
        self.assertEqual(len(self.jail.list_tickets("sa")), 2)
        self.assertEqual(len(self.jail.list_tickets("sb")), 1)

    def test_replay_persisted_filters_by_session_id(self) -> None:
        f = _sample_frame(1, "step_x", "SMP-X")
        self.jail.quarantine_rejected_frame(
            "s-alpha", f, "CONTAMINATION_EXCEEDED", "high", 1, QuarantineCategory.CONTAMINATION_OR_BARCODE
        )
        self.jail.quarantine_rejected_frame(
            "s-beta", f, "BARCODE_COLLISION", "dup", 1, QuarantineCategory.CONTAMINATION_OR_BARCODE
        )
        all_rows = self.jail.replay_persisted()
        alpha_rows = self.jail.replay_persisted(session_id="s-alpha")
        self.assertEqual(len(all_rows), 2)
        self.assertEqual(len(alpha_rows), 1)
        self.assertEqual(alpha_rows[0].session_id, "s-alpha")


if __name__ == "__main__":
    unittest.main()
