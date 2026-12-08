from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from seq_bioflow_parser.coordinator import BioflowRunsheetEngine


def _align_step(name: str, lane: int, sample: str, i7: str | None, i5: str | None) -> str:
    lines = [f"---step: {name}", "stage: align", f"lane: {lane}", f"sample_id: {sample}"]
    if i7 is not None:
        lines.append(f"i7_index: {i7}")
    if i5 is not None:
        lines.append(f"i5_index: {i5}")
    lines.extend(
        [
            "ref_genome: GRCh38.p14",
            "phred_q30: 94.0",
            "contamination_rate: 0.002",
            "@bwa_mem(ref=\"GRCh38.p14\", threads=8)",
            "",
        ]
    )
    return "\n".join(lines)


class TestEngineAdmissionContract(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.engine = BioflowRunsheetEngine(Path(self._tmp.name) / "engine")

    def tearDown(self) -> None:
        self.engine.close()
        self._tmp.cleanup()

    def _run(self, payload: bytes, chunk_sizes: list[int], sid: str = "s") -> dict:
        self.engine.open_session(sid, "FC-E2E")
        if not chunk_sizes:
            self.engine.feed_chunk(sid, payload)
        else:
            pos = 0
            idx = 0
            while pos < len(payload):
                size = chunk_sizes[idx % len(chunk_sizes)]
                piece = payload[pos : pos + max(1, size)]
                pos += len(piece)
                idx += 1
                self.engine.feed_chunk(sid, piece)
        return self.engine.finish_session(sid)

    def test_missing_barcode_end_sample_is_quarantined_at_seal(self) -> None:
        payload = (
            "---step: hdr\nstage: header\nref_genome: GRCh38.p14\n"
            + _align_step("align_partial", 1, "SMP-PART", "ATCGTTCG", None)
        ).encode("utf-8")
        report = self._run(payload, [7])["commit_report"]
        self.assertEqual(report["committed_count"], 0)
        self.assertEqual(report["quarantined_count"], 1)
        ticket = self.engine.list_quarantine_tickets()[0]
        self.assertIn("BARCODE_END_MISSING", ticket.all_violation_codes)

    def test_reverse_complement_end_samples_not_both_admitted(self) -> None:
        payload = (
            "---step: hdr\nstage: header\nref_genome: GRCh38.p14\n"
            + _align_step("align_a", 1, "SMP-A", "ATCGTTCG", "GCTAAGTC")
            + _align_step("align_b", 1, "SMP-B", "CGAACGAT", "TTGGCCAA")
        ).encode("utf-8")
        report = self._run(payload, [13])["commit_report"]
        self.assertEqual(report["committed_count"], 1)
        self.assertEqual(report["quarantined_count"], 1)
        outcomes = report["outcomes"]
        reasons = {o["primary_violation"] for o in outcomes if o["primary_violation"]}
        self.assertIn("BARCODE_COLLISION", reasons)

    def test_split_equivalence_identical_admission_verdict(self) -> None:
        def payload_for(suffix: str) -> bytes:
            # Strict [ACGT] 8-mers verified end-orientation collision-free.
            pairs = {
                "w": (("ACGTACGT", "TGCATGCA"), ("AACCGGTT", "TTGGCCAA")),
                "b": (("ATATGCGC", "GCGCATAT"), ("AGCTAGCT", "TCGATCGA")),
                "r": (("ACACGTGT", "TGTGCACA"), ("AGAGCTCT", "TCTCGAGA")),
            }[suffix]
            (i7_a, i5_a), (i7_b, i5_b) = pairs
            return (
                "---step: hdr\nstage: header\nref_genome: GRCh38.p14\n"
                + _align_step(f"align_a_{suffix}", 3, f"SMP-A-{suffix}", i7_a, i5_a)
                + _align_step(f"align_b_{suffix}", 4, f"SMP-B-{suffix}", i7_b, i5_b)
            ).encode("utf-8")

        whole = self._run(payload_for("w"), [99999], sid="whole")["commit_report"]
        bytewise = self._run(payload_for("b"), [1], sid="bytes")["commit_report"]
        randomish = self._run(payload_for("r"), [3, 11, 1, 17, 5], sid="rand")["commit_report"]
        for report in (whole, bytewise, randomish):
            self.assertEqual(report["committed_count"], 2)
            self.assertEqual(report["quarantined_count"], 0)
        self.assertEqual(
            [o["disposition"] for o in whole["outcomes"]],
            [o["disposition"] for o in bytewise["outcomes"]],
        )
        self.assertEqual(
            [o["disposition"] for o in whole["outcomes"]],
            [o["disposition"] for o in randomish["outcomes"]],
        )


if __name__ == "__main__":
    unittest.main()
