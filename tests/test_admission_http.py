from __future__ import annotations

import json
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from pathlib import Path

from seq_bioflow_parser.coordinator import BioflowRunsheetEngine
from seq_bioflow_parser.http_api import create_http_server


def _request(base_url: str, method: str, path: str, payload: dict | None = None):
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {"Content-Type": "application/json"} if payload is not None else {}
    req = urllib.request.Request(f"{base_url}{path}", data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=5) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        return err.code, json.loads(err.read().decode("utf-8"))


class TestAdmissionHttpApi(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.engine = BioflowRunsheetEngine(Path(self._tmp.name) / "adm")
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

    def test_admission_flow_partial_wait_then_seal_isolates(self) -> None:
        # First sample reports only the i7 end -> held waiting.
        status, res = _request(
            self.base_url,
            "POST",
            "/api/v1/admission/batch",
            {
                "batch_id": "B1",
                "lane": 1,
                "sample_id": "SMP-1",
                "i7_index": "ATCGTTCG",
                "i5_index": "",
            },
        )
        self.assertEqual(status, 200)
        self.assertEqual(res["waiting_count"], 1)
        self.assertEqual(res["released_count"], 0)

        # A complete conflict-free sample from a later batch is released.
        status, res2 = _request(
            self.base_url,
            "POST",
            "/api/v1/admission/batch",
            {
                "batch_id": "B2",
                "lane": 2,
                "sample_id": "SMP-2",
                "i7_index": "AACCGGTT",
                "i5_index": "TTGGCCAA",
            },
        )
        self.assertEqual(status, 200)
        self.assertGreaterEqual(res2["released_count"], 1)

        # Sealing isolates the still-partial first sample.
        status, sealed = _request(self.base_url, "POST", "/api/v1/admission/seal", {})
        self.assertEqual(status, 200)
        self.assertEqual(len(sealed["quarantined_request_ids"]), 1)
        decision = sealed["decisions"][0]
        self.assertEqual(decision["reason"], "PARTIAL_DUAL_INDEX")

    def test_conflicting_batch_quarantined_over_http(self) -> None:
        _request(
            self.base_url,
            "POST",
            "/api/v1/admission/batch",
            {
                "batch_id": "B1",
                "lane": 1,
                "sample_id": "A",
                "i7_index": "ATCGTTCG",
                "i5_index": "GCTAAGTC",
            },
        )
        status, res = _request(
            self.base_url,
            "POST",
            "/api/v1/admission/batch",
            {
                "batch_id": "B2",
                "lane": 1,
                "sample_id": "B",
                "i7_index": "ATCGTTCG",  # same end as A on the same lane
                "i5_index": "TTGGCCAA",
            },
        )
        self.assertEqual(status, 200)
        self.assertEqual(len(res["quarantined_request_ids"]), 1)
        self.assertEqual(res["decisions"][-1]["reason"], "BARCODE_CONFLICT")

    def test_admission_routes_listed(self) -> None:
        status, routes = _request(self.base_url, "GET", "/routes")
        self.assertEqual(status, 200)
        paths = {r["path"] for r in routes["routes"]}
        self.assertIn("/api/v1/admission/batch", paths)
        self.assertIn("/api/v1/admission/seal", paths)


if __name__ == "__main__":
    unittest.main()
