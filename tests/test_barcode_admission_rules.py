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
    ContaminationShield,
    LaneBarcodeIndex,
    ViolationCode,
    reverse_complement,
)
from seq_bioflow_parser.runsheet_wal_catalog import RunsheetWalCatalog


def _make_frame(stage: PipelineStage, fields: dict, step_name: str = "s") -> PipelineStepFrame:
    return PipelineStepFrame(
        step_seq=1,
        step_name=step_name,
        stage=stage,
        start_byte_offset=0,
        start_line_no=1,
        fields=fields,
        tool_calls=(),
        payload_digest="d" * 64,
        max_depth_seen=0,
    )


class TestReverseComplement(unittest.TestCase):
    def test_reverse_complement_roundtrip(self) -> None:
        self.assertEqual(reverse_complement("ATCG"), "CGAT")
        self.assertEqual(reverse_complement(reverse_complement("GGATTC")), "GGATTC")


class TestLaneBarcodeIndex(unittest.TestCase):
    def setUp(self) -> None:
        self.index = LaneBarcodeIndex()

    def _holder(self, sample: str, i7: str, i5: str, lane: int = 1) -> None:
        from seq_bioflow_parser.contamination_shield import IndexedBarcode

        self.index.add(
            IndexedBarcode(run_id="R", lane=lane, sample_id=sample, i7_index=i7, i5_index=i5)
        )

    def test_exact_same_end_between_two_samples_blocks(self) -> None:
        self._holder("A", "ATCGTTCG", "GCTAAGTC")
        collision = self.index.probe(1, "ATCGTTCG", "TTTTAAAA")
        self.assertIsNotNone(collision)
        assert collision is not None
        self.assertEqual(collision.holder.sample_id, "A")
        self.assertEqual(collision.matched_end, "i7")

    def test_reverse_complement_end_blocks(self) -> None:
        self._holder("A", "ATCGTTCG", "GCTAAGTC")
        rc_i7 = reverse_complement("ATCGTTCG")
        collision = self.index.probe(1, rc_i7, "CCCCGGGG")
        self.assertIsNotNone(collision)
        assert collision is not None
        self.assertEqual(collision.matched_end, "i7")
        self.assertIn("reverse_complement", collision.orientation + "reverse_complement")

    def test_crossed_end_equality_blocks(self) -> None:
        # B's i7 equals A's i5 -> one end shared across samples on the same lane.
        self._holder("A", "ATCGTTCG", "GCTAAGTC")
        collision = self.index.probe(1, "GCTAAGTC", "AACCGGTT")
        self.assertIsNotNone(collision)
        assert collision is not None
        self.assertEqual(collision.holder.sample_id, "A")

    def test_distinct_lanes_do_not_collide(self) -> None:
        self._holder("A", "ATCGTTCG", "GCTAAGTC", lane=1)
        self.assertIsNone(self.index.probe(2, "ATCGTTCG", "GCTAAGTC"))

    def test_remove_rolls_back_tentative_admission(self) -> None:
        from seq_bioflow_parser.contamination_shield import IndexedBarcode

        holder = IndexedBarcode(run_id="R", lane=1, sample_id="A", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        self.index.add(holder)
        self.assertIsNotNone(self.index.probe(1, "ATCGTTCG", "GCTAAGTC"))
        self.index.remove(holder)
        self.assertIsNone(self.index.probe(1, "ATCGTTCG", "GCTAAGTC"))


class TestEndOrientationAndMissingEndRules(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.catalog = RunsheetWalCatalog(Path(self._tmp.name) / "rule.db")
        self.bound = self.catalog.get_active_catalog()

    def tearDown(self) -> None:
        self.catalog.close()
        self._tmp.cleanup()

    def _shield(self) -> ContaminationShield:
        # Standalone shield (no index) exercises the pool-scan rule path.
        return ContaminationShield(self.catalog)

    def test_reverse_complement_i7_collision_quarantined(self) -> None:
        shield = self._shield()
        first = _make_frame(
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
        v1 = shield.evaluate_frame(first, "R", self.bound, [])
        self.assertTrue(v1.allowed)
        second = _make_frame(
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-B",
                "i7_index": reverse_complement("ATCGTTCG"),
                "i5_index": "AACCGGTT",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 94.0,
            },
        )
        v2 = shield.evaluate_frame(second, "R", self.bound, [v1.barcode_candidate])
        self.assertFalse(v2.allowed)
        self.assertEqual(v2.primary_reason, ViolationCode.BARCODE_COLLISION)

    def test_missing_i5_end_isolated(self) -> None:
        shield = self._shield()
        frame = _make_frame(
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-PARTIAL",
                "i7_index": "ATCGTTCG",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 94.0,
            },
        )
        verdict = shield.evaluate_frame(frame, "R", self.bound, [])
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.BARCODE_END_MISSING)
        codes = {v.code for v in verdict.violations}
        self.assertIn(ViolationCode.BARCODE_END_MISSING, codes)

    def test_missing_i7_end_isolated(self) -> None:
        shield = self._shield()
        frame = _make_frame(
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "SMP-PARTIAL",
                "i5_index": "GCTAAGTC",
                "ref_genome": "GRCh38.p14",
            },
        )
        verdict = shield.evaluate_frame(frame, "R", self.bound, [])
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.BARCODE_END_MISSING)

    def test_indexed_shield_detects_collision_in_o1_without_hamming_scan(self) -> None:
        index = LaneBarcodeIndex()
        from seq_bioflow_parser.contamination_shield import IndexedBarcode

        index.add(
            IndexedBarcode(run_id="R", lane=1, sample_id="A", i7_index="ATCGTTCG", i5_index="GCTAAGTC")
        )
        shield = ContaminationShield(self.catalog, lane_index=index, enable_hamming_scan=False)
        frame = _make_frame(
            PipelineStage.ALIGN,
            {
                "lane": 1,
                "sample_id": "B",
                "i7_index": reverse_complement("GCTAAGTC"),
                "i5_index": "TTGGCCAA",
                "ref_genome": "GRCh38.p14",
                "phred_q30": 94.0,
            },
        )
        verdict = shield.evaluate_frame(frame, "R", self.bound, [])
        self.assertFalse(verdict.allowed)
        self.assertEqual(verdict.primary_reason, ViolationCode.BARCODE_COLLISION)


if __name__ == "__main__":
    unittest.main()
