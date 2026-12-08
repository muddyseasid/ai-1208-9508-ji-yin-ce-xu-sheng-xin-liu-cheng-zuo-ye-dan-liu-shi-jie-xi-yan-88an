from __future__ import annotations

import argparse
import json
import os
import random
import sys
import tempfile
import time
import tracemalloc
from pathlib import Path
from typing import Any

from seq_bioflow_parser.coordinator import BioflowRunsheetEngine
from seq_bioflow_parser.contamination_shield.barcode_orientation import (
    IndexedBarcode,
    LaneBarcodeIndex,
)
from seq_bioflow_parser.contamination_shield.service import dual_index_distance
from seq_bioflow_parser.flowcell_stream_gate import StaleSessionVersionError
from seq_bioflow_parser.http_api import create_http_server

DNA_BASES = "ACGT"


def _default_data_dir() -> str:
    return os.environ.get("DATA_DIR") or os.path.join(tempfile.gettempdir(), "seq_bioflow_parser")


def _encode_index(num: int, length: int = 8) -> str:
    """Deterministic unique 8-mer DNA barcode from a full base-4 expansion."""
    if num < 0 or num >= (4**length):
        raise ValueError(f"barcode index {num} out of range for length {length}")
    digits = []
    val = num
    for _ in range(length):
        digits.append(val & 3)
        val >>= 2
    return "".join(DNA_BASES[d] for d in digits)


class _SyntheticBarcodeAllocator:
    """Per-lane allocator yielding admission-rule-safe synthetic dual indexes.

    Every emitted pair is verified against the production end-orientation
    collision index (exact equality or reverse complement across any end) and
    the minimum Hamming margin, so synthetic benchmark/fuzz batches are
    guaranteed admissible while remaining fully deterministic.
    """

    def __init__(self) -> None:
        # Built on the production admission rule so synthetic batches are
        # guaranteed collision-free while remaining fully deterministic.
        self._index = LaneBarcodeIndex()
        self._dual_distance = dual_index_distance
        self._next_num: dict[int, int] = {}
        # Lane -> list of already-admitted (i7, i5) pairs, kept so the Hamming
        # margin check stays linear in the per-lane sample count.
        self._lane_pairs: dict[int, list[tuple[str, str]]] = {}

    def allocate(self, lane: int, sample_id: str, run_id: str = "SYNTH") -> tuple[str, str]:
        cursor = self._next_num.get(lane, 1)
        pairs = self._lane_pairs.setdefault(lane, [])
        while True:
            i7 = _encode_index(cursor)
            i5 = _encode_index(cursor + 1)
            cursor += 2
            if self._index.probe(lane, i7, i5) is not None:
                continue
            if any(self._dual_distance(i7, i5, old_i7, old_i5) < 2 for old_i7, old_i5 in pairs):
                continue
            self._index.add(
                IndexedBarcode(
                    run_id=run_id, lane=lane, sample_id=sample_id, i7_index=i7, i5_index=i5
                )
            )
            pairs.append((i7, i5))
            self._next_num[lane] = cursor
            return i7, i5


def build_demo_runsheet() -> bytes:
    script = (
        "---step: runsheet_header\n"
        "stage: header\n"
        "run_id: FC-2026-NOVASEQ-01\n"
        "flowcell: H5K92DSX7\n"
        "ref_genome: GRCh38.p14\n"
        "operator: \"林博士🧬_临床测序中心\"\n"
        "read_budget: 45_000_000\n"
        "\n"
        "---step: qc_lane1_onco\n"
        "stage: qc\n"
        "lane: 1\n"
        "sample_id: SMP-ONCO-101\n"
        "phred_q30: 94.8\n"
        "contamination_rate: 0.004\n"
        "reads_counted: 12,450,000\n"
        "note: \"肿瘤配对样本\\n无接头残留\"\n"
        "@fastqc_summary(lane=1, sample=\"SMP-ONCO-101\", q30=94.8)\n"
        "\n"
        "---step: align_lane1_onco\n"
        "stage: align\n"
        "lane: 1\n"
        "sample_id: SMP-ONCO-101\n"
        "i7_index: ATCGTTCG\n"
        "i5_index: GCTAAGTC\n"
        "ref_genome: GRCh38.p14\n"
        "contamination_rate: 0.004\n"
        "chimerism_pct: 1.2\n"
        "phred_q30: 94.8\n"
        "params:\n"
        "  threads: 16\n"
        "  mark_duplicates: true\n"
        "  regions:\n"
        "    - chr1\n"
        "    - chr17\n"
        "@bwa_mem(ref=\"GRCh38.p14\", sample=\"SMP-ONCO-101\", threads=16)\n"
        "\n"
        "---step: align_lane1_tainted_collision\n"
        "stage: align\n"
        "lane: 1\n"
        "sample_id: SMP-ONCO-102\n"
        "i7_index: ATCGTTCA\n"
        "i5_index: GCTAAGTC\n"
        "ref_genome: GRCh38.p14\n"
        "contamination_rate: 0.045\n"
        "chimerism_pct: 6.8\n"
        "phred_q30: 81.0\n"
        "@bwa_mem(ref=\"GRCh38.p14\", sample=\"SMP-ONCO-102\", threads=16)\n"
        "\n"
        "---step: call_lane1_onco\n"
        "stage: variant_call\n"
        "lane: 1\n"
        "sample_id: SMP-ONCO-101\n"
        "i7_index: ATCGTTCG\n"
        "i5_index: GCTAAGTC\n"
        "ref_genome: GRCh38.p14\n"
        "contamination_rate: 0.004\n"
        "phred_q30: 94.8\n"
        "@gatk_haplotype(ref=\"GRCh38.p14\", sample=\"SMP-ONCO-101\", ploidy=2)\n"
    )
    return b"\xef\xbb\xbf" + script.encode("utf-8")


def run_demo(data_dir: str) -> dict[str, Any]:
    target_dir = Path(data_dir) / "demo_run"
    target_dir.mkdir(parents=True, exist_ok=True)
    db_file = target_dir / "runsheet_catalog.db"
    for suffix in ("", "-wal", "-shm"):
        p = Path(f"{db_file}{suffix}")
        if p.exists():
            p.unlink()

    engine = BioflowRunsheetEngine(target_dir)
    try:
        payload = build_demo_runsheet()
        equiv = engine.verify_split_equivalence(payload, seed=42)

        engine.open_session("sess-demo-01", "FC-2026-NOVASEQ-01")
        early_seen = 0
        for offset in range(0, len(payload), 13):
            batch = engine.feed_chunk("sess-demo-01", payload[offset : offset + 13])
            early_seen += sum(
                1 for o in batch.outcomes if o.disposition.value == "EARLY_EMITTED"
            )
        finish_res = engine.finish_session("sess-demo-01")

        # Demonstrate catalog upgrade and rollback isolating a stale session.
        engine.open_session("sess-stale-02", "FC-2026-NOVASEQ-02")
        stale_chunk = (
            "---step: hdr2\nstage: header\nref_genome: GRCh38.p14\n"
            "---step: align2\nstage: align\nlane: 2\nsample_id: SMP-201\n"
            "i7_index: CCGGAATT\ni5_index: TTGGCCAA\nref_genome: GRCh38.p14\n"
            "phred_q30: 93.0\ncontamination_rate: 0.002\n"
        ).encode("utf-8")
        engine.feed_chunk("sess-stale-02", stale_chunk)

        upgrade = engine.publish_catalog_version(
            expected_revision=1,
            genome_version="T2T-CHM13v2.0",
            index_checksum="sha256:chm13v2-bwa2-2026b",
        )
        rollback = engine.rollback_catalog_version(target_revision=1, expected_revision=2)

        stale_rejected = False
        try:
            engine.feed_chunk("sess-stale-02", b"---step: extra\nstage: qc\n")
        except StaleSessionVersionError:
            stale_rejected = True
        stale_finish = engine.finish_session("sess-stale-02")

        return {
            "ok": True,
            "mode": "demo",
            "split_equivalence": equiv,
            "early_emitted_before_eof": early_seen,
            "primary_session_commit": finish_res["commit_report"],
            "quarantined_in_primary": finish_res["jail_summary"]["total_quarantined"],
            "catalog_upgrade_revision": upgrade["catalog"]["revision"],
            "catalog_rollback_revision": rollback["catalog"]["revision"],
            "stale_session_rejected": stale_rejected,
            "stale_session_fenced": stale_finish["commit_report"]["fenced_stale"],
            "catalog_stats": engine.catalog.stats(),
        }
    finally:
        engine.close()


def run_bench(items: int, data_dir: str) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="bioflow_bench_") as tmp_dir:
        engine = BioflowRunsheetEngine(Path(tmp_dir))
        try:
            full_blocks: list[bytes] = [
                (
                    "---step: bench_header\n"
                    "stage: header\n"
                    "run_id: FC-BENCH-01\n"
                    "ref_genome: GRCh38.p14\n"
                ).encode("utf-8")
            ]
            barcode_allocator = _SyntheticBarcodeAllocator()
            for idx in range(items):
                lane = (idx % 8) + 1
                i7, i5 = barcode_allocator.allocate(
                    lane, f"SMP-{idx:05d}", run_id="FC-BENCH-01"
                )
                if idx % 3 == 0:
                    block = (
                        f"---step: qc_{idx}\n"
                        "stage: qc\n"
                        f"lane: {lane}\n"
                        f"sample_id: SMP-{idx:05d}\n"
                        "phred_q30: 93.4\n"
                        "contamination_rate: 0.003\n"
                        f"reads_counted: {10_000_000 + idx}\n"
                        f"@fastqc_summary(lane={lane}, sample=\"SMP-{idx:05d}\")\n"
                    )
                else:
                    block = (
                        f"---step: align_{idx}\n"
                        "stage: align\n"
                        f"lane: {lane}\n"
                        f"sample_id: SMP-{idx:05d}\n"
                        f"i7_index: {i7}\n"
                        f"i5_index: {i5}\n"
                        "ref_genome: GRCh38.p14\n"
                        "phred_q30: 92.5\n"
                        "contamination_rate: 0.004\n"
                        "chimerism_pct: 1.1\n"
                        f"@bwa_mem(ref=\"GRCh38.p14\", sample=\"SMP-{idx:05d}\", threads=8)\n"
                    )
                full_blocks.append(block.encode("utf-8"))

            full_payload = b"".join(full_blocks)
            # The allocator only generates synthetic input data; release its
            # private lane index before measurement so peak memory reflects the
            # engine itself rather than the data-generation fixture.
            del barcode_allocator
            tracemalloc.start()
            t0 = time.perf_counter()

            # Benchmark isolated streaming parser throughput + chunk latency across mixed chunks.
            latencies_ms: list[float] = []
            engine.open_session("sess-bench", "FC-BENCH-01")
            chunk_cursor = 0
            chunk_step = 512
            while chunk_cursor < len(full_payload):
                piece = full_payload[chunk_cursor : chunk_cursor + chunk_step]
                chunk_cursor += len(piece)
                c0 = time.perf_counter()
                engine.feed_chunk("sess-bench", piece)
                latencies_ms.append((time.perf_counter() - c0) * 1000.0)

            finish_out = engine.finish_session("sess-bench")
            elapsed_s = time.perf_counter() - t0
            _, peak_bytes = tracemalloc.get_traced_memory()
            tracemalloc.stop()

            latencies_ms.sort()
            p95_idx = min(len(latencies_ms) - 1, int(len(latencies_ms) * 0.95))
            p95_ms = latencies_ms[p95_idx] if latencies_ms else 0.0
            commit_rep = finish_out["commit_report"]
            return {
                "ok": True,
                "mode": "bench",
                "data_dir_configured": data_dir,
                "items": items,
                "payload_bytes": len(full_payload),
                "elapsed_seconds": round(elapsed_s, 4),
                "steps_per_second": round(items / max(elapsed_s, 1e-6), 1),
                "throughput_mib_per_sec": round(
                    (len(full_payload) / (1024.0 * 1024.0)) / max(elapsed_s, 1e-6), 2
                ),
                "chunk_p95_ms": round(p95_ms, 3),
                "peak_memory_kib": round(peak_bytes / 1024.0, 1),
                "early_emitted": commit_rep["early_emitted_count"],
                "committed": commit_rep["committed_count"],
                "quarantined": commit_rep["quarantined_count"],
            }
        finally:
            engine.close()


def run_fuzz(seed: int, iterations: int, data_dir: str) -> dict[str, Any]:
    rng = random.Random(seed)
    with tempfile.TemporaryDirectory(prefix="bioflow_fuzz_") as tmp_dir:
        engine = BioflowRunsheetEngine(Path(tmp_dir))
        try:
            equiv_passed = 0
            total_quarantined = 0
            total_decode_faults = 0
            total_committed = 0
            fuzz_allocator = _SyntheticBarcodeAllocator()

            for it in range(iterations):
                include_bom = rng.choice([True, False])
                inject_bad_utf8 = (it % 3 == 0)
                inject_illegal_jump = (it % 4 == 0)
                inject_unclosed_tool = (it % 5 == 0)
                inject_deep_nest = (it % 6 == 0)
                inject_truncated_tail = (it % 7 == 0)

                parts: list[bytes] = []
                if include_bom:
                    parts.append(b"\xef\xbb\xbf")

                parts.append(
                    (
                        f"---step: hdr_{it}\n"
                        "stage: header\n"
                        f"run_id: FC-FUZZ-{it:03d}\n"
                        "ref_genome: GRCh38.p14\n"
                        "note: \"模糊测试🧬_测试\\u4e2d\\u6587\"\n"
                    ).encode("utf-8")
                )
                parts.append(
                    (
                        f"---step: qc_{it}\n"
                        "stage: qc\n"
                        "lane: 1\n"
                        f"sample_id: SMP-F{it:03d}\n"
                        "phred_q30: 93.1\n"
                        f"reads_counted: {1_000_000 + it * 1000}\n"
                        f"@fastqc_summary(lane=1, sample=\"SMP-F{it:03d}\")\n"
                    ).encode("utf-8")
                )

                if inject_bad_utf8:
                    parts.append(b"---step: bad_utf8\nstage: qc\nnote: ok_\xff\xfe\x80_\xe4\xb8A_tail\n")
                if inject_illegal_jump:
                    parts.append(
                        f"---step: illegal_call_{it}\nstage: variant_call\nsample_id: SMP-BAD-{it}\n".encode("utf-8")
                    )
                if inject_unclosed_tool:
                    parts.append(
                        b"---step: unclosed_tool\nstage: align\nsample_id: SMP-U\n@bwa_mem(ref=\"GRCh38.p14\", threads=4\n"
                    )
                if inject_deep_nest:
                    nest = ["---step: deep_nest", "stage: qc"]
                    for depth in range(11):
                        nest.append("  " * depth + f"lvl{depth}:")
                    nest.append("  " * 11 + "leaf: 1")
                    parts.append(("\n".join(nest) + "\n").encode("utf-8"))

                i7, i5 = fuzz_allocator.allocate(
                    (it % 4) + 1, f"SMP-F{it:03d}", run_id=f"FC-FUZZ-{it:03d}"
                )
                parts.append(
                    (
                        f"---step: align_ok_{it}\n"
                        "stage: align\n"
                        f"lane: {(it % 4) + 1}\n"
                        f"sample_id: SMP-F{it:03d}\n"
                        f"i7_index: {i7}\n"
                        f"i5_index: {i5}\n"
                        "ref_genome: GRCh38.p14\n"
                        "phred_q30: 94.0\n"
                        "contamination_rate: 0.005\n"
                        f"@bwa_mem(ref=\"GRCh38.p14\", sample=\"SMP-F{it:03d}\", threads=4)\n"
                    ).encode("utf-8")
                )

                if inject_truncated_tail:
                    parts.append(b"---step: truncated_tail\nstage: align\nparams:\n")

                payload = b"".join(parts)
                eq = engine.verify_split_equivalence(payload, seed=seed + it)
                if eq["equivalent"]:
                    equiv_passed += 1

                sid = f"fuzz-sess-{it:03d}"
                engine.open_session(sid, f"FC-FUZZ-{it:03d}")
                pos = 0
                while pos < len(payload):
                    step_sz = rng.randint(1, 19)
                    engine.feed_chunk(sid, payload[pos : pos + step_sz])
                    pos += step_sz
                fin = engine.finish_session(sid)
                total_decode_faults += fin["decode_fault_count"]
                total_quarantined += fin["jail_summary"]["total_quarantined"]
                total_committed += fin["commit_report"]["committed_count"]

            all_ok = equiv_passed == iterations and total_committed >= iterations
            return {
                "ok": all_ok,
                "mode": "fuzz",
                "seed": seed,
                "iterations": iterations,
                "data_dir_configured": data_dir,
                "split_equivalence_passed": equiv_passed,
                "total_committed": total_committed,
                "total_quarantined": total_quarantined,
                "total_decode_faults": total_decode_faults,
            }
        finally:
            engine.close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="seq_bioflow_parser",
        description="Streaming sequencing bioinformatics runsheet parser and contamination shield",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_demo = sub.add_parser("demo", help="Run end-to-end sequencing runsheet demo")
    p_demo.add_argument("--data-dir", default=_default_data_dir())

    p_bench = sub.add_parser("bench", help="Run streaming throughput and memory benchmark")
    p_bench.add_argument("--items", type=int, default=600)
    p_bench.add_argument("--data-dir", default=_default_data_dir())

    p_fuzz = sub.add_parser("fuzz", help="Run arbitrary-split and adversarial fault fuzzing")
    p_fuzz.add_argument("--seed", type=int, default=42)
    p_fuzz.add_argument("--iterations", type=int, default=40)
    p_fuzz.add_argument("--data-dir", default=_default_data_dir())

    p_serve = sub.add_parser("serve", help="Start built-in ThreadingHTTPServer API")
    p_serve.add_argument("--host", default="0.0.0.0")
    p_serve.add_argument("--port", type=int, default=8000)
    p_serve.add_argument("--data-dir", default=_default_data_dir())

    args = parser.parse_args(argv)

    if args.command == "demo":
        res = run_demo(args.data_dir)
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.command == "bench":
        res = run_bench(max(1, args.items), args.data_dir)
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.command == "fuzz":
        res = run_fuzz(args.seed, max(1, args.iterations), args.data_dir)
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.command == "serve":
        engine = BioflowRunsheetEngine(args.data_dir)
        server = create_http_server(engine, host=args.host, port=args.port)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            server.server_close()
            engine.close()
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
