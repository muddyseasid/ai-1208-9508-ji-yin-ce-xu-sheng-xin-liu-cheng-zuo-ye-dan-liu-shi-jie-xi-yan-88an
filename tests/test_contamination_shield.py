from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from seq_bioflow_parser.bio_pipeline_fsm import (
    PipelineStage,
    PipelineStepFrame,
    ToolInvocation,
)
from seq_bioflow_parser.contamination_shield import (
    BarcodeCandidate,
    ContaminationShield,
    ViolationCode,
    dna_hamming_distance,
    dual_index_distance,
)
from seq_bioflow_parser.runsheet_wal_catalog import (
    BarcodeRegistration,
    RunsheetWalCatalog,
)


def _make_frame(
    step_name: str,
    stage: PipelineStage,
    fields: dict,
    tool_calls: tuple[ToolInvocation, ...] = (),
    step_seq: int = 1,
) -> PipelineStepFrame:
    return PipelineStepFrame(
        step_seq=step_seq,
        step_name=step_name,
        stage=stage,
        start_byte_offset=0,
        start_line_no=1,
        fields=fields,
        tool_calls=tool_calls,
        payload_digest="d" * 64,
        max_depth_seen=0,
    )


class TestContaminationShield(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.catalog = RunsheetWalCatalog(Path(self._tmp.name) / "shield.db")
        self.shield = ContaminationShield(self.catalog)
        self.bound = self.catalog.get_active_catalog()

    def tearDown(self) -> None:
        self.catalog.close()
        self._tmp.cleanup()

    def test_clean_dual_index_step_passes_with_observed_hamming_margin(self) -> None:
        self.assertEqual(dna_hamming_distance("ATCGTTCG", "ATCGTTCA"), 1)
        self.assertEqual(dual_index_distance("ATCGTTCG", "GCTAAGTC", "CCGGAATT", "TTGGCCAA"), 15)

        existing = [
            BarcodeCandidate("RUN-1", 1, "SMP-001", "ATCGTTCG", "GCTAAGTC"),
        ]
        frame = _make_frame(
            "align_clean",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-002",
                "i7_index": "CCGGAATT",
                "i5_index": "TTGGCCAA",
                "ref_genome": "GRCh38.p14",
                "contamination_rate": 0.005,
                "chimerism_pct": 1.4,
                "phred_q30": 93.2,
            },
            tool_calls=(ToolInvocation("bwa_mem", {"ref": "GRCh38.p14", "threads": 8}, 10, 120),),
        )
        verdict = self.shield.evaluate_frame(frame, "RUN-1", self.bound, existing)
        self.assertTrue(verdict.allowed)
        self.assertIsNone(verdict.primary_reason)
        self.assertEqual(verdict.min_observed_hamming, 15)

    def test_multi_rule_conflict_precedence_and_hamming_collision(self) -> None:
        existing = [BarcodeCandidate("RUN-1", 1, "SMP-001", "ATCGTTCG", "GCTAAGTC")]
        frame = _make_frame(
            "align_multi_fault",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-002",
                "i7_index": "ATCGTTCA",  # 1-bp mismatch from SMP-001 (< min_hamming_distance=2)
                "i5_index": "GCTAAGTC",
                "ref_genome": "hg19_legacy",  # VERSION_MISMATCH (rank 100)
                "contamination_rate": 0.08,   # CONTAMINATION_EXCEEDED (rank 80)
                "phred_q30": 72.0,            # PHRED_Q30_LOW (rank 60)
            },
            tool_calls=(ToolInvocation("rogue_aligner", {"threads": 4}, 12, 140),),  # TOOL_POLICY (rank 70)
        )
        verdict = self.shield.evaluate_frame(frame, "RUN-1", self.bound, existing)
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.VERSION_MISMATCH)
        codes = [v.code for v in verdict.violations]
        self.assertEqual(
            codes,
            [
                ViolationCode.VERSION_MISMATCH,
                ViolationCode.BARCODE_COLLISION,
                ViolationCode.CONTAMINATION_EXCEEDED,
                ViolationCode.TOOL_POLICY_VIOLATION,
                ViolationCode.PHRED_Q30_LOW,
            ],
        )

    def test_cross_batch_persisted_barcode_carryover_blocked(self) -> None:
        self.catalog.register_barcode(
            BarcodeRegistration(
                run_id="RUN-PREV",
                lane=2,
                sample_id="SMP-OLD",
                i7_index="ACTGACTG",
                i5_index="TGCATGCA",
                catalog_revision=1,
                session_id="sess-prev",
            )
        )
        frame = _make_frame(
            "align_carryover",
            PipelineStage.ALIGN,
            {
                "lane": 2,
                "sample_id": "SMP-NEW",
                "i7_index": "ACTGACTG",
                "i5_index": "TGCATGCA",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 95.0,
            },
        )
        verdict = self.shield.evaluate_frame(frame, "RUN-NEW", self.bound)
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.BARCODE_COLLISION)
        self.assertEqual(verdict.min_observed_hamming, 0)

    def test_same_sample_advancing_stages_reuses_own_barcode_without_collision(self) -> None:
        existing = [BarcodeCandidate("RUN-1", 1, "SMP-001", "ATCGTTCG", "GCTAAGTC")]
        frame = _make_frame(
            "call_same_sample",
            PipelineStage.VARIANT_CALL,
            {
                "lane": 1,
                "sample_id": "SMP-001",
                "i7_index": "ATCGTTCG",
                "i5_index": "GCTAAGTC",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 94.0,
            },
        )
        verdict = self.shield.evaluate_frame(frame, "RUN-1", self.bound, existing)
        self.assertTrue(verdict.allowed)

    def test_negative_control_ntc_read_leakage_and_chimerism_blocked(self) -> None:
        frame = _make_frame(
            "align_ntc",
            PipelineStage.ALIGN,
            {
                "lane": 3,
                "sample_id": "NTC-BLANK-01",
                "i7_index": "GGGGAAAA",
                "i5_index": "CCCCTTTT",
                "ref_genome": "GRCh38.p14",
                "reads_counted": 1850,
                "chimerism_pct": 7.5,
                "phred_q30": 92.0,
            },
        )
        verdict = self.shield.evaluate_frame(frame, "RUN-NTC", self.bound)
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.CONTAMINATION_EXCEEDED)
        self.assertEqual(len(verdict.violations), 2)

    def test_unauthorized_tool_and_shell_metacharacter_injection_blocked(self) -> None:
        frame = _make_frame(
            "align_inject",
            PipelineStage.ALIGN,
            {
                "lane": 4,
                "sample_id": "SMP-INJ",
                "i7_index": "AACCGGTT",
                "i5_index": "TTGGCCAA",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 95.0,
            },
            tool_calls=(
                ToolInvocation(
                    "bwa_mem",
                    {"ref": "GRCh38.p14", "threads": 256, "sample": "SMP;rm -rf /"},
                    20,
                    200,
                ),
            ),
        )
        verdict = self.shield.evaluate_frame(frame, "RUN-INJ", self.bound)
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.TOOL_POLICY_VIOLATION)
        self.assertEqual(len(verdict.violations), 2)

    def test_low_phred_q30_blocks_execution_but_not_qc_stage(self) -> None:
        qc_frame = _make_frame(
            "qc_low",
            PipelineStage.QC,
            {"lane": 1, "sample_id": "SMP-LOW", "phred_q30": 70.0, "ref_genome": "GRCh38.p14"},
        )
        self.assertTrue(self.shield.evaluate_frame(qc_frame, "RUN-Q", self.bound).allowed)

        align_frame = _make_frame(
            "align_low",
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-LOW",
                "i7_index": "ATATGCGC",
                "i5_index": "CGCGATAT",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 70.0,
            },
        )
        verdict = self.shield.evaluate_frame(align_frame, "RUN-Q", self.bound)
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.PHRED_Q30_LOW)


if __name__ == "__main__":
    unittest.main()
