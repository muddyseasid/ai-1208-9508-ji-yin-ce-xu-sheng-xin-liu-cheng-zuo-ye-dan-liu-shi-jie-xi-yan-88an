from __future__ import annotations

import hashlib
import tempfile
import unittest
from pathlib import Path

from seq_bioflow_parser.bio_pipeline_fsm import (
    PipelineStage,
    PipelineStepFrame,
    ToolInvocation,
)
from seq_bioflow_parser.contamination_shield import ContaminationShield
from seq_bioflow_parser.job_commit_arbiter import (
    ArbiterDisposition,
    JobCommitArbiter,
)
from seq_bioflow_parser.runsheet_wal_catalog import RunsheetWalCatalog
from seq_bioflow_parser.tainted_step_jail import TaintedStepJail


def _frame(
    step_seq: int,
    step_name: str,
    stage: PipelineStage,
    fields: dict,
    tool_calls: tuple[ToolInvocation, ...] = (),
    digest_seed: str | None = None,
) -> PipelineStepFrame:
    seed = digest_seed or f"{step_seq}:{step_name}:{sorted(fields.items())}"
    digest = hashlib.sha256(seed.encode("utf-8")).hexdigest()
    return PipelineStepFrame(
        step_seq=step_seq,
        step_name=step_name,
        stage=stage,
        start_byte_offset=step_seq * 40,
        start_line_no=step_seq * 4,
        fields=fields,
        tool_calls=tool_calls,
        payload_digest=digest,
        max_depth_seen=0,
    )


class TestJobCommitArbiter(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.catalog = RunsheetWalCatalog(Path(self._tmp.name) / "arbiter.db")
        self.shield = ContaminationShield(self.catalog)
        self.jail = TaintedStepJail(self.catalog)
        self.arbiter = JobCommitArbiter(self.catalog, self.shield, self.jail)
        self.bound = self.catalog.get_active_catalog()

    def tearDown(self) -> None:
        self.catalog.close()
        self._tmp.cleanup()

    def test_readonly_qc_step_early_emits_while_align_buffers_until_commit(self) -> None:
        qc = _frame(
            1,
            "qc_lane1",
            PipelineStage.QC,
            {"lane": 1, "sample_id": "SMP-101", "phred_q30": 95.1},
            tool_calls=(ToolInvocation("fastqc_summary", {"lane": 1}, 3, 20),),
        )
        out_qc = self.arbiter.submit_frame("s1", "RUN-1", qc, self.bound)
        self.assertEqual(out_qc.disposition, ArbiterDisposition.EARLY_EMITTED)
        self.assertIsNotNone(out_qc.early_event)
        self.assertEqual(self.arbiter.pending_count("s1"), 0)

        align = _frame(
            2,
            "align_lane1",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-101",
                "i7_index": "ATCGTTCG",
                "i5_index": "GCTAAGTC",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 95.1,
                "contamination_rate": 0.002,
            },
            tool_calls=(ToolInvocation("bwa_mem", {"ref": "GRCh38.p14", "threads": 8}, 9, 90),),
        )
        out_align = self.arbiter.submit_frame("s1", "RUN-1", align, self.bound)
        self.assertEqual(out_align.disposition, ArbiterDisposition.BUFFERED_PENDING)
        self.assertEqual(self.arbiter.pending_count("s1"), 1)
        # Verify nothing committed before flush.
        self.assertEqual(len(self.catalog.list_committed_steps("RUN-1")), 0)

        report = self.arbiter.flush_and_commit_session("s1", "RUN-1", self.bound)
        self.assertFalse(report.fenced_stale)
        self.assertEqual(report.early_emitted_count, 1)
        self.assertEqual(report.committed_count, 1)
        self.assertEqual(len(self.catalog.list_committed_steps("RUN-1")), 1)

    def test_version_rollback_isolates_stale_session_and_blocks_dirty_commit(self) -> None:
        # Upgrade catalog to rev 2 and open session bound to rev 2.
        rev2 = self.catalog.publish_catalog_version(
            expected_revision=1,
            genome_version="T2T-CHM13v2.0",
            index_checksum="sha256:chm13-bad-idx",
        )
        align_rev2 = _frame(
            1,
            "align_rev2",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-STALE",
                "i7_index": "CCGGAATT",
                "i5_index": "TTGGCCAA",
                "ref_genome": "T2T-CHM13v2.0",
                "phred_q30": 94.0,
            },
        )
        out = self.arbiter.submit_frame("sess-rev2", "RUN-ROLLBACK", align_rev2, rev2)
        self.assertEqual(out.disposition, ArbiterDisposition.BUFFERED_PENDING)

        # Operator rolls back catalog to revision 1 -> creates active revision 3.
        rev3 = self.catalog.rollback_catalog_version(target_revision=1, expected_revision=2)
        self.assertEqual(rev3.revision, 3)
        self.assertEqual(rev3.genome_version, "GRCh38.p14")

        # Flushing the stale session must fence its uncommitted frame without writing committed_steps.
        report = self.arbiter.flush_and_commit_session("sess-rev2", "RUN-ROLLBACK", rev2)
        self.assertTrue(report.fenced_stale)
        self.assertEqual(report.committed_count, 0)
        self.assertEqual(report.quarantined_count, 1)
        self.assertEqual(len(self.catalog.list_committed_steps("RUN-ROLLBACK")), 0)
        self.assertEqual(self.jail.session_summary("sess-rev2").total_quarantined, 1)

    def test_smuggled_write_tool_in_qc_stage_forced_through_buffered_shield(self) -> None:
        smuggled = _frame(
            1,
            "qc_smuggle",
            PipelineStage.QC,
            {"lane": 1, "sample_id": "SMP-SMG", "ref_genome": "GRCh38.p14"},
            tool_calls=(ToolInvocation("flowcell_launch", {"sample": "SMP-SMG"}, 4, 30),),
        )
        self.assertFalse(self.arbiter.is_readonly_step(smuggled, self.bound))
        out = self.arbiter.submit_frame("s-smg", "RUN-SMG", smuggled, self.bound)
        self.assertEqual(out.disposition, ArbiterDisposition.BUFFERED_PENDING)

    def test_tainted_step_quarantined_without_blocking_following_valid_steps(self) -> None:
        bad = _frame(
            1,
            "align_tainted",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-BAD",
                "i7_index": "ATCGTTCG",
                "i5_index": "GCTAAGTC",
                "ref_genome": "GRCh38.p14",
                "contamination_rate": 0.09,
                "phred_q30": 93.0,
            },
        )
        good = _frame(
            2,
            "align_clean",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-GOOD",
                "i7_index": "CCGGAATT",
                "i5_index": "TTGGCCAA",
                "ref_genome": "GRCh38.p14",
                "contamination_rate": 0.002,
                "phred_q30": 94.0,
            },
        )
        self.arbiter.submit_frame("s-mix", "RUN-MIX", bad, self.bound)
        self.arbiter.submit_frame("s-mix", "RUN-MIX", good, self.bound)
        rep = self.arbiter.flush_and_commit_session("s-mix", "RUN-MIX", self.bound)
        self.assertEqual(rep.quarantined_count, 1)
        self.assertEqual(rep.committed_count, 1)
        self.assertEqual(rep.outcomes[0].disposition, ArbiterDisposition.QUARANTINED)
        self.assertEqual(rep.outcomes[1].disposition, ArbiterDisposition.COMMITTED)

    def test_idempotent_retry_replays_cleanly_and_tampered_payload_quarantined(self) -> None:
        f1 = _frame(
            1,
            "align_idem",
            PipelineStage.ALIGN,
            {
                "lane": 2,
                "sample_id": "SMP-IDEM",
                "i7_index": "AACCGGTT",
                "i5_index": "TTGGCCAA",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 95.0,
            },
            digest_seed="stable-payload-v1",
        )
        self.arbiter.submit_frame("s-r1", "RUN-IDEM", f1, self.bound)
        rep1 = self.arbiter.flush_and_commit_session("s-r1", "RUN-IDEM", self.bound)
        self.assertEqual(rep1.committed_count, 1)

        # Identical retry replays idempotently.
        self.arbiter.submit_frame("s-r2", "RUN-IDEM", f1, self.bound)
        rep2 = self.arbiter.flush_and_commit_session("s-r2", "RUN-IDEM", self.bound)
        self.assertEqual(rep2.replayed_count, 1)
        self.assertEqual(rep2.committed_count, 0)

        # Tampered digest with same idempotency key is quarantined.
        f_tampered = _frame(
            1,
            "align_idem",
            PipelineStage.ALIGN,
            {
                "lane": 2,
                "sample_id": "SMP-IDEM",
                "i7_index": "AACCGGTT",
                "i5_index": "TTGGCCAA",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 95.0,
            },
            digest_seed="tampered-payload-v2",
        )
        self.arbiter.submit_frame("s-r3", "RUN-IDEM", f_tampered, self.bound)
        rep3 = self.arbiter.flush_and_commit_session("s-r3", "RUN-IDEM", self.bound)
        self.assertEqual(rep3.quarantined_count, 1)
        self.assertEqual(rep3.outcomes[0].primary_violation, "IDEMPOTENCY_CONFLICT")

    def test_intra_session_barcode_collision_caught_during_batch_commit(self) -> None:
        first = _frame(
            1,
            "align_a",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-A",
                "i7_index": "ATCGTTCG",
                "i5_index": "GCTAAGTC",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 94.0,
            },
        )
        second = _frame(
            2,
            "align_b",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-B",
                "i7_index": "ATCGTTCA",  # 1-bp mismatch from SMP-A
                "i5_index": "GCTAAGTC",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 94.0,
            },
        )
        self.arbiter.submit_frame("s-col", "RUN-COL", first, self.bound)
        self.arbiter.submit_frame("s-col", "RUN-COL", second, self.bound)
        rep = self.arbiter.flush_and_commit_session("s-col", "RUN-COL", self.bound)
        self.assertEqual(rep.committed_count, 1)
        self.assertEqual(rep.quarantined_count, 1)
        self.assertEqual(rep.outcomes[1].primary_violation, "BARCODE_COLLISION")

    def test_fence_stale_buffers_empties_pending_queues_on_catalog_upgrade(self) -> None:
        pending_frame = _frame(
            1,
            "align_pending",
            PipelineStage.ALIGN,
            {
                "lane": 3,
                "sample_id": "SMP-P",
                "i7_index": "GGGGAAAA",
                "i5_index": "CCCCTTTT",
                "ref_genome": "GRCh38.p14",
            },
        )
        self.arbiter.submit_frame("s-pend", "RUN-PEND", pending_frame, self.bound)
        self.assertEqual(self.arbiter.pending_count("s-pend"), 1)

        new_cat = self.catalog.publish_catalog_version(
            expected_revision=1,
            genome_version="GRCh38.p15",
            index_checksum="sha256:p15",
        )
        fenced = self.arbiter.fence_stale_buffers(new_cat.revision)
        self.assertIn("s-pend", fenced)
        self.assertEqual(self.arbiter.pending_count("s-pend"), 0)
        self.assertEqual(len(fenced["s-pend"]), 1)


if __name__ == "__main__":
    unittest.main()
