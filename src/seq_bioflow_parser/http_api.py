from __future__ import annotations

import base64
import json
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any
from urllib.parse import parse_qs, urlparse

from seq_bioflow_parser.coordinator import BioflowRunsheetEngine
from seq_bioflow_parser.flowcell_stream_gate import (
    BufferBackpressureError,
    SessionAlreadyExistsError,
    SessionCapacityError,
    SessionNotFoundError,
    StaleSessionVersionError,
    StreamGateError,
)
from seq_bioflow_parser.runsheet_wal_catalog import (
    OptimisticLockError,
    VersionNotFoundError,
)

ROUTE_MANIFEST: tuple[dict[str, str], ...] = (
    {"method": "GET", "path": "/healthz", "summary": "Liveness and active catalog status"},
    {"method": "GET", "path": "/routes", "summary": "Registered HTTP API route catalog"},
    {"method": "GET", "path": "/api/v1/catalog/version", "summary": "Active genome catalog and history"},
    {"method": "POST", "path": "/api/v1/catalog/version", "summary": "Publish new genome catalog version"},
    {"method": "POST", "path": "/api/v1/catalog/rollback", "summary": "Rollback catalog and fence stale sessions"},
    {"method": "GET", "path": "/api/v1/sessions", "summary": "List stream sessions"},
    {"method": "POST", "path": "/api/v1/sessions", "summary": "Open version-locked streaming session"},
    {"method": "POST", "path": "/api/v1/sessions/{session_id}/feed", "summary": "Feed byte chunk into session"},
    {"method": "POST", "path": "/api/v1/sessions/{session_id}/finish", "summary": "Flush EOF and commit session"},
    {"method": "GET", "path": "/api/v1/runsheets", "summary": "List committed executable runsheet steps"},
    {"method": "GET", "path": "/api/v1/quarantine", "summary": "List quarantined tainted steps"},
    {"method": "POST", "path": "/api/v1/admission/batch", "summary": "Register and arbitrate a concurrent batch sample claim"},
    {"method": "POST", "path": "/api/v1/admission/seal", "summary": "Seal admission window and isolate partial dual-index claims"},
)


class BioflowHttpServer(ThreadingHTTPServer):
    allow_reuse_address = True
    daemon_threads = True

    def __init__(self, server_address: tuple[str, int], engine: BioflowRunsheetEngine) -> None:
        self.engine = engine
        super().__init__(server_address, BioflowRequestHandler)


class BioflowRequestHandler(BaseHTTPRequestHandler):
    server: BioflowHttpServer

    def log_message(self, format: str, *args: Any) -> None:
        return

    def _send_json(self, status: int, payload: dict[str, Any]) -> None:
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _read_json_body(self) -> dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        if length <= 0:
            return {}
        raw = self.rfile.read(length)
        if not raw:
            return {}
        parsed = json.loads(raw.decode("utf-8"))
        if not isinstance(parsed, dict):
            raise ValueError("JSON request body must be an object")
        return parsed

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path.rstrip("/") or "/"
        qs = parse_qs(parsed.query)
        engine = self.server.engine

        if path == "/healthz":
            self._send_json(
                HTTPStatus.OK,
                {"ok": True, "service": "seq_bioflow_parser", "catalog": engine.catalog.stats()},
            )
            return

        if path == "/routes":
            self._send_json(HTTPStatus.OK, {"ok": True, "routes": list(ROUTE_MANIFEST)})
            return

        if path == "/api/v1/catalog/version":
            active = engine.catalog.get_active_catalog()
            history = [c.to_dict() for c in engine.catalog.list_catalog_history()]
            self._send_json(
                HTTPStatus.OK,
                {"ok": True, "active": active.to_dict(), "history": history},
            )
            return

        if path == "/api/v1/sessions":
            sessions = [s.to_dict() for s in engine.gate.list_sessions()]
            self._send_json(
                HTTPStatus.OK,
                {
                    "ok": True,
                    "global_pending_bytes": engine.gate.global_pending_bytes,
                    "sessions": sessions,
                },
            )
            return

        if path == "/api/v1/runsheets":
            run_id = qs.get("run_id", [None])[0]
            limit = int(qs.get("limit", ["200"])[0])
            items = [r.to_dict() for r in engine.list_committed_runsheets(run_id=run_id, limit=limit)]
            self._send_json(HTTPStatus.OK, {"ok": True, "count": len(items), "items": items})
            return

        if path == "/api/v1/quarantine":
            session_id = qs.get("session_id", [None])[0]
            limit = int(qs.get("limit", ["200"])[0])
            persisted = [r.to_dict() for r in engine.jail.replay_persisted(session_id=session_id, limit=limit)]
            self._send_json(HTTPStatus.OK, {"ok": True, "count": len(persisted), "items": persisted})
            return

        self._send_json(HTTPStatus.NOT_FOUND, {"ok": False, "error": f"Unknown route: {path}"})

    def do_POST(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path.rstrip("/")
        engine = self.server.engine

        try:
            body = self._read_json_body()
        except (ValueError, UnicodeDecodeError) as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": f"Invalid JSON body: {exc}"})
            return

        try:
            if path == "/api/v1/catalog/version":
                expected_revision = int(body["expected_revision"])
                genome_version = str(body["genome_version"])
                index_checksum = str(body.get("index_checksum", f"sha256:{genome_version.lower()}"))
                overrides = {
                    k: body[k]
                    for k in (
                        "min_hamming_distance",
                        "max_contamination_rate",
                        "max_chimerism_pct",
                        "min_phred_q30",
                        "ntc_max_reads",
                        "allowed_tools",
                        "readonly_tools",
                    )
                    if k in body
                }
                result = engine.publish_catalog_version(
                    expected_revision=expected_revision,
                    genome_version=genome_version,
                    index_checksum=index_checksum,
                    **overrides,
                )
                self._send_json(HTTPStatus.CREATED, {"ok": True, **result})
                return

            if path == "/api/v1/catalog/rollback":
                target_revision = int(body["target_revision"])
                expected_revision = int(body["expected_revision"])
                result = engine.rollback_catalog_version(
                    target_revision=target_revision,
                    expected_revision=expected_revision,
                )
                self._send_json(HTTPStatus.OK, {"ok": True, **result})
                return

            if path == "/api/v1/sessions":
                session_id = str(body["session_id"])
                run_id = str(body["run_id"])
                snap = engine.open_session(session_id=session_id, run_id=run_id)
                self._send_json(HTTPStatus.CREATED, {"ok": True, "session": snap.to_dict()})
                return

            if path.startswith("/api/v1/sessions/"):
                rest = path[len("/api/v1/sessions/") :]
                parts = rest.split("/")
                if len(parts) == 2 and parts[1] == "feed":
                    session_id = parts[0]
                    if "chunk_b64" in body:
                        raw = base64.b64decode(str(body["chunk_b64"]))
                    elif "chunk_text" in body:
                        raw = str(body["chunk_text"]).encode("utf-8")
                    else:
                        raise ValueError("Provide either 'chunk_text' or 'chunk_b64'")
                    feed_result = engine.feed_chunk(session_id=session_id, chunk=raw)
                    self._send_json(HTTPStatus.OK, {"ok": True, **feed_result.to_dict()})
                    return

                if len(parts) == 2 and parts[1] == "finish":
                    session_id = parts[0]
                    finish_result = engine.finish_session(session_id=session_id)
                    self._send_json(HTTPStatus.OK, {"ok": True, **finish_result})
                    return

            if path == "/api/v1/admission/batch":
                result = engine.admit_batch(
                    batch_id=str(body["batch_id"]),
                    lane=int(body["lane"]),
                    sample_id=str(body["sample_id"]),
                    i7_index=str(body.get("i7_index", "") or ""),
                    i5_index=str(body.get("i5_index", "") or ""),
                )
                self._send_json(HTTPStatus.OK, {"ok": True, **result.to_dict()})
                return

            if path == "/api/v1/admission/seal":
                result = engine.seal_batch_admissions()
                self._send_json(HTTPStatus.OK, {"ok": True, **result.to_dict()})
                return

            self._send_json(HTTPStatus.NOT_FOUND, {"ok": False, "error": f"Unknown route: {path}"})
        except KeyError as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": f"Missing required field: {exc}"})
        except (ValueError, TypeError) as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": str(exc)})
        except (SessionNotFoundError, VersionNotFoundError) as exc:
            self._send_json(HTTPStatus.NOT_FOUND, {"ok": False, "error": str(exc)})
        except BufferBackpressureError as exc:
            self._send_json(HTTPStatus.TOO_MANY_REQUESTS, {"ok": False, "error": str(exc)})
        except (
            OptimisticLockError,
            StaleSessionVersionError,
            SessionAlreadyExistsError,
            SessionCapacityError,
            StreamGateError,
        ) as exc:
            self._send_json(HTTPStatus.CONFLICT, {"ok": False, "error": str(exc)})


def create_http_server(
    engine: BioflowRunsheetEngine, host: str = "0.0.0.0", port: int = 8000
) -> BioflowHttpServer:
    return BioflowHttpServer((host, port), engine)
