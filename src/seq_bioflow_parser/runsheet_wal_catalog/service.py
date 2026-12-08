from __future__ import annotations

import json
import sqlite3
import threading
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from seq_bioflow_parser.runsheet_wal_catalog.contracts import (
    BarcodeRegistration,
    CatalogPolicySnapshot,
    CommittedStepRecord,
    IdempotencyConflictError,
    OptimisticLockError,
    QuarantineLogRecord,
    SessionCheckpointRecord,
    VersionNotFoundError,
)

DEFAULT_ALLOWED_TOOLS: tuple[str, ...] = (
    "fastqc_summary",
    "lane_telemetry",
    "adapter_trim",
    "bwa_mem",
    "minimap2_align",
    "gatk_haplotype",
    "annovar_annotate",
    "flowcell_launch",
)
DEFAULT_READONLY_TOOLS: tuple[str, ...] = ("fastqc_summary", "lane_telemetry")


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


class RunsheetWalCatalog:
    """SQLite WAL catalog for genome policy versions, barcode ledger, checkpoints, and manifests."""

    def __init__(self, db_path: str | Path) -> None:
        self.db_path = Path(db_path)
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.RLock()
        self._conn = sqlite3.connect(
            str(self.db_path),
            isolation_level=None,
            check_same_thread=False,
        )
        self._conn.row_factory = sqlite3.Row
        self._init_schema()
        self._seed_initial_catalog()

    def _init_schema(self) -> None:
        with self._lock:
            self._conn.execute("PRAGMA journal_mode=WAL")
            self._conn.execute("PRAGMA synchronous=NORMAL")
            self._conn.execute("PRAGMA busy_timeout=5000")
            self._conn.execute("PRAGMA foreign_keys=ON")
            self._conn.executescript(
                """
                CREATE TABLE IF NOT EXISTS catalog_versions (
                    revision INTEGER PRIMARY KEY,
                    genome_version TEXT NOT NULL,
                    index_checksum TEXT NOT NULL,
                    min_hamming_distance INTEGER NOT NULL,
                    max_contamination_rate REAL NOT NULL,
                    max_chimerism_pct REAL NOT NULL,
                    min_phred_q30 REAL NOT NULL,
                    ntc_max_reads INTEGER NOT NULL,
                    allowed_tools_json TEXT NOT NULL,
                    readonly_tools_json TEXT NOT NULL,
                    rollback_from INTEGER,
                    created_at TEXT NOT NULL
                );
                CREATE TABLE IF NOT EXISTS catalog_active_head (
                    singleton_id INTEGER PRIMARY KEY CHECK (singleton_id = 1),
                    active_revision INTEGER NOT NULL REFERENCES catalog_versions(revision)
                );
                CREATE TABLE IF NOT EXISTS barcode_ledger (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    run_id TEXT NOT NULL,
                    lane INTEGER NOT NULL,
                    sample_id TEXT NOT NULL,
                    i7_index TEXT NOT NULL,
                    i5_index TEXT NOT NULL,
                    catalog_revision INTEGER NOT NULL,
                    session_id TEXT NOT NULL,
                    created_at TEXT NOT NULL,
                    UNIQUE (lane, i7_index, i5_index, run_id)
                );
                CREATE INDEX IF NOT EXISTS idx_barcode_lane ON barcode_ledger(lane);
                CREATE TABLE IF NOT EXISTS session_checkpoints (
                    session_id TEXT PRIMARY KEY,
                    run_id TEXT NOT NULL,
                    bound_revision INTEGER NOT NULL,
                    bound_genome_version TEXT NOT NULL,
                    bytes_consumed INTEGER NOT NULL,
                    last_step_seq INTEGER NOT NULL,
                    status TEXT NOT NULL,
                    updated_at TEXT NOT NULL
                );
                CREATE TABLE IF NOT EXISTS committed_steps (
                    idempotency_key TEXT PRIMARY KEY,
                    session_id TEXT NOT NULL,
                    run_id TEXT NOT NULL,
                    step_seq INTEGER NOT NULL,
                    step_name TEXT NOT NULL,
                    stage TEXT NOT NULL,
                    sample_id TEXT NOT NULL,
                    genome_version TEXT NOT NULL,
                    catalog_revision INTEGER NOT NULL,
                    payload_digest TEXT NOT NULL,
                    payload_json TEXT NOT NULL,
                    committed_at TEXT NOT NULL
                );
                CREATE INDEX IF NOT EXISTS idx_committed_run ON committed_steps(run_id, step_seq);
                CREATE TABLE IF NOT EXISTS quarantine_archive (
                    quarantine_id TEXT PRIMARY KEY,
                    session_id TEXT NOT NULL,
                    step_name TEXT NOT NULL,
                    reason_code TEXT NOT NULL,
                    detail TEXT NOT NULL,
                    byte_offset INTEGER NOT NULL,
                    raw_excerpt TEXT NOT NULL,
                    catalog_revision INTEGER NOT NULL,
                    extra_json TEXT NOT NULL,
                    created_at TEXT NOT NULL
                );
                CREATE INDEX IF NOT EXISTS idx_quarantine_session ON quarantine_archive(session_id);
                """
            )

    def _seed_initial_catalog(self) -> None:
        with self._lock:
            row = self._conn.execute(
                "SELECT active_revision FROM catalog_active_head WHERE singleton_id = 1"
            ).fetchone()
            if row is not None:
                return
            now = _utc_now()
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                again = self._conn.execute(
                    "SELECT active_revision FROM catalog_active_head WHERE singleton_id = 1"
                ).fetchone()
                if again is None:
                    self._conn.execute(
                        """
                        INSERT INTO catalog_versions (
                            revision, genome_version, index_checksum,
                            min_hamming_distance, max_contamination_rate,
                            max_chimerism_pct, min_phred_q30, ntc_max_reads,
                            allowed_tools_json, readonly_tools_json,
                            rollback_from, created_at
                        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                        """,
                        (
                            1,
                            "GRCh38.p14",
                            "sha256:grch38p14-bwa2-2026a",
                            2,
                            0.02,
                            5.0,
                            85.0,
                            500,
                            json.dumps(list(DEFAULT_ALLOWED_TOOLS)),
                            json.dumps(list(DEFAULT_READONLY_TOOLS)),
                            None,
                            now,
                        ),
                    )
                    self._conn.execute(
                        "INSERT INTO catalog_active_head (singleton_id, active_revision) VALUES (1, 1)"
                    )
                self._conn.execute("COMMIT")
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

    @staticmethod
    def _row_to_catalog(row: sqlite3.Row) -> CatalogPolicySnapshot:
        return CatalogPolicySnapshot(
            revision=int(row["revision"]),
            genome_version=str(row["genome_version"]),
            index_checksum=str(row["index_checksum"]),
            min_hamming_distance=int(row["min_hamming_distance"]),
            max_contamination_rate=float(row["max_contamination_rate"]),
            max_chimerism_pct=float(row["max_chimerism_pct"]),
            min_phred_q30=float(row["min_phred_q30"]),
            ntc_max_reads=int(row["ntc_max_reads"]),
            allowed_tools=tuple(json.loads(row["allowed_tools_json"])),
            readonly_tools=tuple(json.loads(row["readonly_tools_json"])),
            created_at=str(row["created_at"]),
            rollback_from=int(row["rollback_from"]) if row["rollback_from"] is not None else None,
        )

    def journal_mode(self) -> str:
        with self._lock:
            row = self._conn.execute("PRAGMA journal_mode").fetchone()
            return str(row[0]).lower() if row else ""

    def get_active_catalog(self) -> CatalogPolicySnapshot:
        with self._lock:
            row = self._conn.execute(
                """
                SELECT cv.* FROM catalog_versions cv
                JOIN catalog_active_head h ON h.active_revision = cv.revision
                WHERE h.singleton_id = 1
                """
            ).fetchone()
            if row is None:
                raise VersionNotFoundError("Active catalog head missing")
            return self._row_to_catalog(row)

    def get_catalog_revision(self, revision: int) -> CatalogPolicySnapshot:
        with self._lock:
            row = self._conn.execute(
                "SELECT * FROM catalog_versions WHERE revision = ?",
                (revision,),
            ).fetchone()
            if row is None:
                raise VersionNotFoundError(f"Catalog revision {revision} not found")
            return self._row_to_catalog(row)

    def list_catalog_history(self) -> list[CatalogPolicySnapshot]:
        with self._lock:
            rows = self._conn.execute(
                "SELECT * FROM catalog_versions ORDER BY revision ASC"
            ).fetchall()
            return [self._row_to_catalog(r) for r in rows]

    def publish_catalog_version(
        self,
        expected_revision: int,
        genome_version: str,
        index_checksum: str,
        min_hamming_distance: int | None = None,
        max_contamination_rate: float | None = None,
        max_chimerism_pct: float | None = None,
        min_phred_q30: float | None = None,
        ntc_max_reads: int | None = None,
        allowed_tools: tuple[str, ...] | list[str] | None = None,
        readonly_tools: tuple[str, ...] | list[str] | None = None,
        rollback_from: int | None = None,
    ) -> CatalogPolicySnapshot:
        with self._lock:
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                head = self._conn.execute(
                    "SELECT active_revision FROM catalog_active_head WHERE singleton_id = 1"
                ).fetchone()
                actual_rev = int(head["active_revision"])
                if actual_rev != expected_revision:
                    raise OptimisticLockError(expected_revision, actual_rev, "publish_catalog_version")
                cur = self._row_to_catalog(
                    self._conn.execute(
                        "SELECT * FROM catalog_versions WHERE revision = ?", (actual_rev,)
                    ).fetchone()
                )
                max_row = self._conn.execute("SELECT MAX(revision) AS m FROM catalog_versions").fetchone()
                next_rev = int(max_row["m"]) + 1
                now = _utc_now()
                tools_allowed = list(allowed_tools) if allowed_tools is not None else list(cur.allowed_tools)
                tools_readonly = list(readonly_tools) if readonly_tools is not None else list(cur.readonly_tools)
                self._conn.execute(
                    """
                    INSERT INTO catalog_versions (
                        revision, genome_version, index_checksum,
                        min_hamming_distance, max_contamination_rate,
                        max_chimerism_pct, min_phred_q30, ntc_max_reads,
                        allowed_tools_json, readonly_tools_json,
                        rollback_from, created_at
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        next_rev,
                        genome_version,
                        index_checksum,
                        cur.min_hamming_distance if min_hamming_distance is None else int(min_hamming_distance),
                        cur.max_contamination_rate if max_contamination_rate is None else float(max_contamination_rate),
                        cur.max_chimerism_pct if max_chimerism_pct is None else float(max_chimerism_pct),
                        cur.min_phred_q30 if min_phred_q30 is None else float(min_phred_q30),
                        cur.ntc_max_reads if ntc_max_reads is None else int(ntc_max_reads),
                        json.dumps(tools_allowed),
                        json.dumps(tools_readonly),
                        rollback_from,
                        now,
                    ),
                )
                updated = self._conn.execute(
                    """
                    UPDATE catalog_active_head
                    SET active_revision = ?
                    WHERE singleton_id = 1 AND active_revision = ?
                    """,
                    (next_rev, expected_revision),
                )
                if updated.rowcount != 1:
                    raise OptimisticLockError(expected_revision, actual_rev, "head_update")
                self._conn.execute("COMMIT")
                return self.get_catalog_revision(next_rev)
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

    def rollback_catalog_version(
        self, target_revision: int, expected_revision: int
    ) -> CatalogPolicySnapshot:
        target = self.get_catalog_revision(target_revision)
        return self.publish_catalog_version(
            expected_revision=expected_revision,
            genome_version=target.genome_version,
            index_checksum=target.index_checksum,
            min_hamming_distance=target.min_hamming_distance,
            max_contamination_rate=target.max_contamination_rate,
            max_chimerism_pct=target.max_chimerism_pct,
            min_phred_q30=target.min_phred_q30,
            ntc_max_reads=target.ntc_max_reads,
            allowed_tools=target.allowed_tools,
            readonly_tools=target.readonly_tools,
            rollback_from=target_revision,
        )

    def upsert_session_checkpoint(self, record: SessionCheckpointRecord) -> None:
        with self._lock:
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                self._conn.execute(
                    """
                    INSERT INTO session_checkpoints (
                        session_id, run_id, bound_revision, bound_genome_version,
                        bytes_consumed, last_step_seq, status, updated_at
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                    ON CONFLICT(session_id) DO UPDATE SET
                        run_id = excluded.run_id,
                        bound_revision = excluded.bound_revision,
                        bound_genome_version = excluded.bound_genome_version,
                        bytes_consumed = excluded.bytes_consumed,
                        last_step_seq = excluded.last_step_seq,
                        status = excluded.status,
                        updated_at = excluded.updated_at
                    """,
                    (
                        record.session_id,
                        record.run_id,
                        record.bound_revision,
                        record.bound_genome_version,
                        record.bytes_consumed,
                        record.last_step_seq,
                        record.status,
                        record.updated_at or _utc_now(),
                    ),
                )
                self._conn.execute("COMMIT")
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

    def get_session_checkpoint(self, session_id: str) -> SessionCheckpointRecord | None:
        with self._lock:
            row = self._conn.execute(
                "SELECT * FROM session_checkpoints WHERE session_id = ?",
                (session_id,),
            ).fetchone()
            if row is None:
                return None
            return SessionCheckpointRecord(
                session_id=str(row["session_id"]),
                run_id=str(row["run_id"]),
                bound_revision=int(row["bound_revision"]),
                bound_genome_version=str(row["bound_genome_version"]),
                bytes_consumed=int(row["bytes_consumed"]),
                last_step_seq=int(row["last_step_seq"]),
                status=str(row["status"]),
                updated_at=str(row["updated_at"]),
            )

    def fence_stale_sessions(self, active_revision: int) -> list[str]:
        with self._lock:
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                rows = self._conn.execute(
                    """
                    SELECT session_id FROM session_checkpoints
                    WHERE status = 'ACTIVE' AND bound_revision != ?
                    """,
                    (active_revision,),
                ).fetchall()
                stale_ids = [str(r["session_id"]) for r in rows]
                if stale_ids:
                    now = _utc_now()
                    self._conn.execute(
                        """
                        UPDATE session_checkpoints
                        SET status = 'FENCED_STALE', updated_at = ?
                        WHERE status = 'ACTIVE' AND bound_revision != ?
                        """,
                        (now, active_revision),
                    )
                self._conn.execute("COMMIT")
                return stale_ids
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

    def register_barcode(self, barcode: BarcodeRegistration) -> None:
        with self._lock:
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                self._conn.execute(
                    """
                    INSERT OR IGNORE INTO barcode_ledger (
                        run_id, lane, sample_id, i7_index, i5_index,
                        catalog_revision, session_id, created_at
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        barcode.run_id,
                        barcode.lane,
                        barcode.sample_id,
                        barcode.i7_index.upper(),
                        barcode.i5_index.upper(),
                        barcode.catalog_revision,
                        barcode.session_id,
                        barcode.created_at or _utc_now(),
                    ),
                )
                self._conn.execute("COMMIT")
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

    def list_barcodes(self, lane: int | None = None) -> list[BarcodeRegistration]:
        with self._lock:
            if lane is None:
                rows = self._conn.execute(
                    "SELECT * FROM barcode_ledger ORDER BY id ASC"
                ).fetchall()
            else:
                rows = self._conn.execute(
                    "SELECT * FROM barcode_ledger WHERE lane = ? ORDER BY id ASC",
                    (lane,),
                ).fetchall()
            return [
                BarcodeRegistration(
                    run_id=str(r["run_id"]),
                    lane=int(r["lane"]),
                    sample_id=str(r["sample_id"]),
                    i7_index=str(r["i7_index"]),
                    i5_index=str(r["i5_index"]),
                    catalog_revision=int(r["catalog_revision"]),
                    session_id=str(r["session_id"]),
                    created_at=str(r["created_at"]),
                )
                for r in rows
            ]

    def commit_step_atomic(
        self,
        step: CommittedStepRecord,
        expected_revision: int,
        barcode: BarcodeRegistration | None = None,
    ) -> CommittedStepRecord:
        with self._lock:
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                head = self._conn.execute(
                    "SELECT active_revision FROM catalog_active_head WHERE singleton_id = 1"
                ).fetchone()
                actual_rev = int(head["active_revision"])
                if actual_rev != expected_revision:
                    raise OptimisticLockError(expected_revision, actual_rev, "commit_step_atomic")

                existing = self._conn.execute(
                    "SELECT * FROM committed_steps WHERE idempotency_key = ?",
                    (step.idempotency_key,),
                ).fetchone()
                if existing is not None:
                    stored_digest = str(existing["payload_digest"])
                    if stored_digest != step.payload_digest:
                        raise IdempotencyConflictError(
                            step.idempotency_key, stored_digest, step.payload_digest
                        )
                    self._conn.execute("COMMIT")
                    return CommittedStepRecord(
                        idempotency_key=str(existing["idempotency_key"]),
                        session_id=str(existing["session_id"]),
                        run_id=str(existing["run_id"]),
                        step_seq=int(existing["step_seq"]),
                        step_name=str(existing["step_name"]),
                        stage=str(existing["stage"]),
                        sample_id=str(existing["sample_id"]),
                        genome_version=str(existing["genome_version"]),
                        catalog_revision=int(existing["catalog_revision"]),
                        payload_digest=stored_digest,
                        payload_json=str(existing["payload_json"]),
                        committed_at=str(existing["committed_at"]),
                        replayed=True,
                    )

                now = step.committed_at or _utc_now()
                self._conn.execute(
                    """
                    INSERT INTO committed_steps (
                        idempotency_key, session_id, run_id, step_seq, step_name,
                        stage, sample_id, genome_version, catalog_revision,
                        payload_digest, payload_json, committed_at
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        step.idempotency_key,
                        step.session_id,
                        step.run_id,
                        step.step_seq,
                        step.step_name,
                        step.stage,
                        step.sample_id,
                        step.genome_version,
                        step.catalog_revision,
                        step.payload_digest,
                        step.payload_json,
                        now,
                    ),
                )
                if barcode is not None:
                    self._conn.execute(
                        """
                        INSERT OR IGNORE INTO barcode_ledger (
                            run_id, lane, sample_id, i7_index, i5_index,
                            catalog_revision, session_id, created_at
                        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                        """,
                        (
                            barcode.run_id,
                            barcode.lane,
                            barcode.sample_id,
                            barcode.i7_index.upper(),
                            barcode.i5_index.upper(),
                            barcode.catalog_revision,
                            barcode.session_id,
                            now,
                        ),
                    )
                self._conn.execute("COMMIT")
                return CommittedStepRecord(
                    idempotency_key=step.idempotency_key,
                    session_id=step.session_id,
                    run_id=step.run_id,
                    step_seq=step.step_seq,
                    step_name=step.step_name,
                    stage=step.stage,
                    sample_id=step.sample_id,
                    genome_version=step.genome_version,
                    catalog_revision=step.catalog_revision,
                    payload_digest=step.payload_digest,
                    payload_json=step.payload_json,
                    committed_at=now,
                    replayed=False,
                )
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

    def list_committed_steps(
        self, run_id: str | None = None, limit: int = 200
    ) -> list[CommittedStepRecord]:
        with self._lock:
            if run_id is None:
                rows = self._conn.execute(
                    "SELECT * FROM committed_steps ORDER BY committed_at ASC, step_seq ASC LIMIT ?",
                    (limit,),
                ).fetchall()
            else:
                rows = self._conn.execute(
                    """
                    SELECT * FROM committed_steps
                    WHERE run_id = ?
                    ORDER BY step_seq ASC LIMIT ?
                    """,
                    (run_id, limit),
                ).fetchall()
            return [
                CommittedStepRecord(
                    idempotency_key=str(r["idempotency_key"]),
                    session_id=str(r["session_id"]),
                    run_id=str(r["run_id"]),
                    step_seq=int(r["step_seq"]),
                    step_name=str(r["step_name"]),
                    stage=str(r["stage"]),
                    sample_id=str(r["sample_id"]),
                    genome_version=str(r["genome_version"]),
                    catalog_revision=int(r["catalog_revision"]),
                    payload_digest=str(r["payload_digest"]),
                    payload_json=str(r["payload_json"]),
                    committed_at=str(r["committed_at"]),
                    replayed=False,
                )
                for r in rows
            ]

    def record_quarantine(self, entry: QuarantineLogRecord) -> None:
        with self._lock:
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                self._conn.execute(
                    """
                    INSERT OR REPLACE INTO quarantine_archive (
                        quarantine_id, session_id, step_name, reason_code, detail,
                        byte_offset, raw_excerpt, catalog_revision, extra_json, created_at
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        entry.quarantine_id,
                        entry.session_id,
                        entry.step_name,
                        entry.reason_code,
                        entry.detail,
                        entry.byte_offset,
                        entry.raw_excerpt,
                        entry.catalog_revision,
                        json.dumps(entry.extra, ensure_ascii=False),
                        entry.created_at or _utc_now(),
                    ),
                )
                self._conn.execute("COMMIT")
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

    def list_quarantine_entries(
        self, session_id: str | None = None, limit: int = 200
    ) -> list[QuarantineLogRecord]:
        with self._lock:
            if session_id is None:
                rows = self._conn.execute(
                    "SELECT * FROM quarantine_archive ORDER BY created_at ASC LIMIT ?",
                    (limit,),
                ).fetchall()
            else:
                rows = self._conn.execute(
                    """
                    SELECT * FROM quarantine_archive
                    WHERE session_id = ?
                    ORDER BY created_at ASC LIMIT ?
                    """,
                    (session_id, limit),
                ).fetchall()
            return [
                QuarantineLogRecord(
                    quarantine_id=str(r["quarantine_id"]),
                    session_id=str(r["session_id"]),
                    step_name=str(r["step_name"]),
                    reason_code=str(r["reason_code"]),
                    detail=str(r["detail"]),
                    byte_offset=int(r["byte_offset"]),
                    raw_excerpt=str(r["raw_excerpt"]),
                    catalog_revision=int(r["catalog_revision"]),
                    created_at=str(r["created_at"]),
                    extra=json.loads(r["extra_json"]) if r["extra_json"] else {},
                )
                for r in rows
            ]

    def stats(self) -> dict[str, Any]:
        with self._lock:
            active = self.get_active_catalog()
            counts = {
                "committed_steps": int(self._conn.execute("SELECT COUNT(*) FROM committed_steps").fetchone()[0]),
                "barcodes": int(self._conn.execute("SELECT COUNT(*) FROM barcode_ledger").fetchone()[0]),
                "quarantined": int(self._conn.execute("SELECT COUNT(*) FROM quarantine_archive").fetchone()[0]),
                "sessions": int(self._conn.execute("SELECT COUNT(*) FROM session_checkpoints").fetchone()[0]),
            }
            return {
                "journal_mode": self.journal_mode(),
                "active_revision": active.revision,
                "active_genome_version": active.genome_version,
                "counts": counts,
            }

    def close(self) -> None:
        with self._lock:
            self._conn.close()
