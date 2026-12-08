from __future__ import annotations

import base64
import io
import json
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from contextlib import redirect_stdout
from pathlib import Path

from seq_bioflow_parser.cli import build_demo_runsheet, main as cli_main
from seq_bioflow_parser.coordinator import BioflowRunsheetEngine
from seq_bioflow_parser.http_api import create_http_server


def _http_request(
    base_url: str,
    method: str,
    path: str,
    payload: dict | None = None,
) -> tuple[int, dict]:
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {"Content-Type": "application/json"} if payload is not None else {}
    req = urllib.request.Request(f"{base_url}{path}", data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=5) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        return err.code, json.loads(err.read().decode("utf-8"))


class TestCliAndHttpApi(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.data_dir = Path(self._tmp.name)
        self.engine = BioflowRunsheetEngine(self.data_dir / "http_srv")
        self.server = create_http_server(self.engine, host="127.0.0.1", port=0)
        port = self.server.server_address[1]
        self.base_url = f"http://127.0.0.1:{port}"
        self._thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self._thread.start()

    def tearDown(self) -> None:
        self.server.shutdown()
        self.server.server_close()
        self._thread.join(timeout=3)
        self.engine.close()
        self._tmp.cleanup()

    def test_cli_demo_exits_zero_and_reports_equivalence_and_rollback(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            code = cli_main(["demo", "--data-dir", str(self.data_dir / "cli_demo")])
        self.assertEqual(code, 0)
        result = json.loads(buf.getvalue())
        self.assertTrue(result["ok"])
        self.assertTrue(result["split_equivalence"]["equivalent"])
        self.assertGreaterEqual(result["early_emitted_before_eof"], 2)
        self.assertEqual(result["primary_session_commit"]["committed_count"], 2)
        self.assertEqual(result["quarantined_in_primary"], 1)
        self.assertTrue(result["stale_session_rejected"])
        self.assertTrue(result["stale_session_fenced"])

    def test_cli_bench_completes_under_latency_and_memory_budget(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            code = cli_main(
                ["bench", "--items", "240", "--data-dir", str(self.data_dir / "cli_bench")]
            )
        self.assertEqual(code, 0)
        result = json.loads(buf.getvalue())
        self.assertTrue(result["ok"])
        self.assertLess(result["elapsed_seconds"], 2.0)
        self.assertGreater(result["steps_per_second"], 100.0)
        self.assertGreater(result["peak_memory_kib"], 0.0)
        self.assertEqual(result["quarantined"], 0)

    def test_cli_fuzz_passes_all_seeded_equivalence_and_fault_checks(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            code = cli_main(
                [
                    "fuzz",
                    "--seed",
                    "77",
                    "--iterations",
                    "16",
                    "--data-dir",
                    str(self.data_dir / "cli_fuzz"),
                ]
            )
        self.assertEqual(code, 0)
        result = json.loads(buf.getvalue())
        self.assertTrue(result["ok"])
        self.assertEqual(result["split_equivalence_passed"], 16)
        self.assertGreater(result["total_quarantined"], 0)
        self.assertGreater(result["total_decode_faults"], 0)

    def test_http_healthz_routes_and_catalog_version_endpoints(self) -> None:
        status, health = _http_request(self.base_url, "GET", "/healthz")
        self.assertEqual(status, 200)
        self.assertTrue(health["ok"])
        self.assertEqual(health["catalog"]["journal_mode"], "wal")

        status, routes = _http_request(self.base_url, "GET", "/routes")
        self.assertEqual(status, 200)
        paths = {r["path"] for r in routes["routes"]}
        self.assertIn("/api/v1/catalog/version", paths)
        self.assertIn("/api/v1/runsheets", paths)

        status, cat = _http_request(self.base_url, "GET", "/api/v1/catalog/version")
        self.assertEqual(status, 200)
        self.assertEqual(cat["active"]["genome_version"], "GRCh38.p14")

        status, upgraded = _http_request(
            self.base_url,
            "POST",
            "/api/v1/catalog/version",
            {
                "expected_revision": 1,
                "genome_version": "T2T-CHM13v2.0",
                "index_checksum": "sha256:chm13-http",
            },
        )
        self.assertEqual(status, 201)
        self.assertEqual(upgraded["catalog"]["revision"], 2)

        # Optimistic lock conflict on stale expected_revision returns 409.
        status_conflict, err = _http_request(
            self.base_url,
            "POST",
            "/api/v1/catalog/version",
            {"expected_revision": 1, "genome_version": "GRCh38.p15"},
        )
        self.assertEqual(status_conflict, 409)
        self.assertFalse(err["ok"])

    def test_http_streaming_session_feed_finish_runsheets_and_quarantine(self) -> None:
        status, opened = _http_request(
            self.base_url,
            "POST",
            "/api/v1/sessions",
            {"session_id": "http-s1", "run_id": "FC-HTTP-01"},
        )
        self.assertEqual(status, 201)
        self.assertEqual(opened["session"]["bound_revision"], 1)

        raw = build_demo_runsheet()
        # Feed in base64 chunks splitting BOM and multi-byte UTF-8 characters.
        early_total = 0
        for pos in range(0, len(raw), 19):
            chunk_b64 = base64.b64encode(raw[pos : pos + 19]).decode("ascii")
            st, feed_res = _http_request(
                self.base_url,
                "POST",
                "/api/v1/sessions/http-s1/feed",
                {"chunk_b64": chunk_b64},
            )
            self.assertEqual(st, 200)
            early_total += len(feed_res["early_emitted"])
        self.assertGreaterEqual(early_total, 2)

        st, fin = _http_request(self.base_url, "POST", "/api/v1/sessions/http-s1/finish", {})
        self.assertEqual(st, 200)
        self.assertTrue(fin["bom_stripped"])
        self.assertEqual(fin["commit_report"]["committed_count"], 2)
        self.assertEqual(fin["commit_report"]["quarantined_count"], 1)

        st, runs = _http_request(self.base_url, "GET", "/api/v1/runsheets?run_id=FC-HTTP-01")
        self.assertEqual(st, 200)
        self.assertEqual(runs["count"], 2)

        st, quar = _http_request(self.base_url, "GET", "/api/v1/quarantine?session_id=http-s1")
        self.assertEqual(st, 200)
        self.assertEqual(quar["count"], 1)
        self.assertEqual(quar["items"][0]["reason_code"], "BARCODE_COLLISION")

    def test_http_catalog_rollback_fences_open_session_with_conflict(self) -> None:
        _http_request(
            self.base_url,
            "POST",
            "/api/v1/sessions",
            {"session_id": "http-stale", "run_id": "FC-STALE"},
        )
        _http_request(
            self.base_url,
            "POST",
            "/api/v1/sessions/http-stale/feed",
            {
                "chunk_text": (
                    "---step: hdr\nstage: header\nref_genome: GRCh38.p14\n"
                    "---step: a1\nstage: align\nlane: 1\nsample_id: S1\n"
                    "i7_index: AACCGGTT\ni5_index: TTGGCCAA\nref_genome: GRCh38.p14\n"
                )
            },
        )
        st_up, _ = _http_request(
            self.base_url,
            "POST",
            "/api/v1/catalog/version",
            {"expected_revision": 1, "genome_version": "T2T-CHM13v2.0"},
        )
        self.assertEqual(st_up, 201)
        st_rb, rb = _http_request(
            self.base_url,
            "POST",
            "/api/v1/catalog/rollback",
            {"target_revision": 1, "expected_revision": 2},
        )
        self.assertEqual(st_rb, 200)
        self.assertEqual(rb["catalog"]["revision"], 3)
        self.assertEqual(rb["catalog"]["genome_version"], "GRCh38.p14")

        st_feed, _ = _http_request(
            self.base_url,
            "POST",
            "/api/v1/sessions/http-stale/feed",
            {"chunk_text": "---step: late\nstage: qc\n"},
        )
        self.assertEqual(st_feed, 409)

        st_fin, fin = _http_request(self.base_url, "POST", "/api/v1/sessions/http-stale/finish", {})
        self.assertEqual(st_fin, 200)
        self.assertTrue(fin["commit_report"]["fenced_stale"])
        self.assertEqual(fin["commit_report"]["committed_count"], 0)

    def test_http_invalid_payload_and_unknown_session_error_codes(self) -> None:
        st_404, _ = _http_request(self.base_url, "GET", "/api/v1/does-not-exist")
        self.assertEqual(st_404, 404)

        st_missing, _ = _http_request(
            self.base_url,
            "POST",
            "/api/v1/sessions/missing-id/feed",
            {"chunk_text": "hello"},
        )
        self.assertEqual(st_missing, 404)

        st_bad, _ = _http_request(
            self.base_url,
            "POST",
            "/api/v1/sessions",
            {"session_id": "only-id"},
        )
        self.assertEqual(st_bad, 400)


if __name__ == "__main__":
    unittest.main()
