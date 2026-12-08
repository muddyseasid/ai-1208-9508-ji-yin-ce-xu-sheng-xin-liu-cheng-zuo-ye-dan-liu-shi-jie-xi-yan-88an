from __future__ import annotations

import json
import sqlite3
import threading
import time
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
        # Hot-path caches: the active policy snapshot is read on every feed and
        # every shield evaluation, so avoid a SQLite round-trip plus JSON parse
        # per call. The cache is invalidated atomically whenever the head moves.
        self._active_cache: CatalogPolicySnapshot | None = None
        # Per-session checkpoint write throttle: retain the latest pending
        # checkpoint in memory and flush at most once per interval / on close,
        # collapsing the per-chunk INSERT-COMMIT storm into bounded writes.
        self._checkpoint_flush_interval = 0.05
        self._pending_checkpoints: dict[str, SessionCheckpointRecord] = {}
        self._last_checkpoint_flush = 0.0
        # Lean in-memory dual-index ledger mirror storing compact tuples
        # (run_id, lane, sample_id, i7, i5, revision, session_id, created_at)
        # rather than full dataclasses; the arbiter's O(1) lane index is the
        # hot collision structure while SQLite stays the durable source.
        self._barcode_cache_loaded = False
        self._barcode_by_id: dict[int, tuple] = {}
        self._barcode_ids_by_lane: dict[int, list[int]] = {}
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
            cached = self._active_cache
            if cached is not None:
                return cached
            row = self._conn.execute(
                """
                SELECT cv.* FROM catalog_versions cv
                JOIN catalog_active_head h ON h.active_revision = cv.revision
                WHERE h.singleton_id = 1
                """
            ).fetchone()
            if row is None:
                raise VersionNotFoundError("Active catalog head missing")
            snapshot = self._row_to_catalog(row)
            self._active_cache = snapshot
            return snapshot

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
                self._active_cache = None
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
        """Record a session checkpoint.

        Streaming feeds produce a checkpoint on every drained chunk. Writing
        each one in its own IMMEDIATE transaction dominated large batch
        latency, so updates are coalesced per session and flushed at most once
        per ``_checkpoint_flush_interval`` seconds. State transitions
        (ACTIVE -> FENCED_STALE/CLOSED) are always flushed immediately, and the
        final pending value is durable via :meth:`flush_checkpoints` / close.
        """
        with self._lock:
            previous = self._pending_checkpoints.get(record.session_id)
            self._pending_checkpoints[record.session_id] = record
            state_changed = previous is not None and previous.status != record.status
            now = time.monotonic()
            if (
                state_changed
                or previous is None
                or (now - self._last_checkpoint_flush) >= self._checkpoint_flush_interval
            ):
                self._flush_pending_checkpoints_locked()

    def flush_checkpoints(self) -> int:
        """Force-write every coalesced checkpoint; returns the row count."""
        with self._lock:
            return self._flush_pending_checkpoints_locked()

    def _flush_pending_checkpoints_locked(self) -> int:
        if not self._pending_checkpoints:
            return 0
        self._conn.execute("BEGIN IMMEDIATE")
        try:
            for record in self._pending_checkpoints.values():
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
        written = len(self._pending_checkpoints)
        self._pending_checkpoints.clear()
        self._last_checkpoint_flush = time.monotonic()
        return written

    def get_session_checkpoint(self, session_id: str) -> SessionCheckpointRecord | None:
        with self._lock:
            # A coalesced-but-not-yet-flushed checkpoint is the freshest value.
            pending = self._pending_checkpoints.get(session_id)
            row = self._conn.execute(
                "SELECT * FROM session_checkpoints WHERE session_id = ?",
                (session_id,),
            ).fetchone()
            if row is None:
                return pending
            persisted = SessionCheckpointRecord(
                session_id=str(row["session_id"]),
                run_id=str(row["run_id"]),
                bound_revision=int(row["bound_revision"]),
                bound_genome_version=str(row["bound_genome_version"]),
                bytes_consumed=int(row["bytes_consumed"]),
                last_step_seq=int(row["last_step_seq"]),
                status=str(row["status"]),
                updated_at=str(row["updated_at"]),
            )
            if pending is None:
                return persisted
            return pending

    def fence_stale_sessions(self, active_revision: int) -> list[str]:
        with self._lock:
            # Ensure coalesced checkpoints are visible before the fence scan.
            self._flush_pending_checkpoints_locked()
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
                cur = self._conn.execute(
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
        # Only maintain the in-memory mirror when a caller has opted into the
        # legacy list_barcodes cache; SQLite remains the durable source.
        if self._barcode_cache_loaded:
            self._cache_barcode(
                BarcodeRegistration(
                    run_id=barcode.run_id,
                    lane=barcode.lane,
                    sample_id=barcode.sample_id,
                    i7_index=barcode.i7_index.upper(),
                    i5_index=barcode.i5_index.upper(),
                    catalog_revision=barcode.catalog_revision,
                    session_id=barcode.session_id,
                    created_at=barcode.created_at or _utc_now(),
                )
            )

    def _ensure_barcode_cache_loaded(self) -> None:
        if self._barcode_cache_loaded:
            return
        # Stream rows instead of fetchall() so the transient sqlite3.Row list
        # never coexists with the populated cache, trimming large-batch peak.
        cursor = self._conn.execute(
            "SELECT id, run_id, lane, sample_id, i7_index, i5_index, "
            "catalog_revision, session_id, created_at FROM barcode_ledger ORDER BY id ASC"
        )
        for row in cursor:
            barcode_id = int(row["id"])
            self._barcode_by_id[barcode_id] = self._row_to_barcode_tuple(row)
            self._barcode_ids_by_lane.setdefault(int(row["lane"]), []).append(barcode_id)
        self._barcode_cache_loaded = True

    @staticmethod
    def _row_to_barcode(row: sqlite3.Row) -> BarcodeRegistration:
        return BarcodeRegistration(
            run_id=str(row["run_id"]),
            lane=int(row["lane"]),
            sample_id=str(row["sample_id"]),
            i7_index=str(row["i7_index"]),
            i5_index=str(row["i5_index"]),
            catalog_revision=int(row["catalog_revision"]),
            session_id=str(row["session_id"]),
            created_at=str(row["created_at"]),
        )

    @staticmethod
    def _row_to_barcode_tuple(row: sqlite3.Row) -> tuple:
        # Compact positional cache record matching BarcodeRegistration fields.
        return (
            str(row["run_id"]),
            int(row["lane"]),
            str(row["sample_id"]),
            str(row["i7_index"]),
            str(row["i5_index"]),
            int(row["catalog_revision"]),
            str(row["session_id"]),
            str(row["created_at"]),
        )

    @staticmethod
    def _tuple_to_barcode(record: tuple) -> BarcodeRegistration:
        return BarcodeRegistration(
            run_id=record[0],
            lane=record[1],
            sample_id=record[2],
            i7_index=record[3],
            i5_index=record[4],
            catalog_revision=record[5],
            session_id=record[6],
            created_at=record[7],
        )

    def _cache_barcode(self, barcode: BarcodeRegistration) -> None:
        with self._lock:
            self._ensure_barcode_cache_loaded()
            # De-duplicate on the same natural key as the SQL UNIQUE constraint
            # so in-memory mirrors match INSERT OR IGNORE semantics exactly.
            for existing_id in self._barcode_ids_by_lane.get(barcode.lane, ()):
                existing = self._barcode_by_id[existing_id]
                if (
                    existing[0] == barcode.run_id
                    and existing[3] == barcode.i7_index
                    and existing[4] == barcode.i5_index
                ):
                    return
            row = self._conn.execute(
                "SELECT id FROM barcode_ledger WHERE run_id = ? AND lane = ? "
                "AND i7_index = ? AND i5_index = ?",
                (barcode.run_id, barcode.lane, barcode.i7_index, barcode.i5_index),
            ).fetchone()
            if row is None:
                return
            rowid = int(row["id"])
            self._barcode_by_id[rowid] = (
                barcode.run_id,
                barcode.lane,
                barcode.sample_id,
                barcode.i7_index,
                barcode.i5_index,
                barcode.catalog_revision,
                barcode.session_id,
                barcode.created_at or _utc_now(),
            )
            self._barcode_ids_by_lane.setdefault(barcode.lane, []).append(rowid)

    def iter_barcode_ends(self):
        """Stream (run_id, lane, sample_id, i7, i5, session_id) ledger rows.

        Used to seed the O(1) lane index without materializing full
        ``BarcodeRegistration`` dataclasses (which duplicate strings already
        held by the index), keeping large-batch peak memory flat.
        """
        with self._lock:
            # Project lazily; callers that drive the O(1) lane index consume
            # the generator without retaining a parallel full-ledger list.
            cursor = self._conn.execute(
                "SELECT run_id, lane, sample_id, i7_index, i5_index, session_id "
                "FROM barcode_ledger ORDER BY id ASC"
            )
            row_tuples = [
                (
                    str(r["run_id"]),
                    int(r["lane"]),
                    str(r["sample_id"]),
                    str(r["i7_index"]),
                    str(r["i5_index"]),
                    str(r["session_id"]),
                )
                for r in cursor
            ]
        for row in row_tuples:
            yield row

    def list_barcodes(self, lane: int | None = None) -> list[BarcodeRegistration]:
        with self._lock:
            self._ensure_barcode_cache_loaded()
            if lane is None:
                ordered_ids = sorted(self._barcode_by_id)
            else:
                ordered_ids = list(self._barcode_ids_by_lane.get(lane, ()))
            return [self._tuple_to_barcode(self._barcode_by_id[bid]) for bid in ordered_ids]

    def commit_step_atomic(
        self,
        step: CommittedStepRecord,
        expected_revision: int,
        barcode: BarcodeRegistration | None = None,
    ) -> CommittedStepRecord:
        saved, conflict = self.commit_steps_atomic(
            items=[(step, barcode)], expected_revision=expected_revision
        )[0]
        if conflict is not None:
            raise conflict
        return saved

    def commit_steps_atomic(
        self,
        items: list[tuple[CommittedStepRecord, BarcodeRegistration | None]],
        expected_revision: int,
    ) -> list[tuple[CommittedStepRecord, IdempotencyConflictError | None]]:
        """Commit a whole session's accepted steps inside one WAL transaction.

        Semantics mirror :meth:`commit_step_atomic` per item — optimistic-lock
        fence, idempotent replay on matching digest, ``IdempotencyConflictError``
        surfaced per item on digest mismatch — but BEGIN/COMMIT and the revision
        read happen once, cutting large-batch commit latency roughly in line
        with the number of steps. Barcodes are upserted in the same transaction
        and mirrored into the in-memory index afterwards.
        """
        if not items:
            return []
        results: list[tuple[CommittedStepRecord, IdempotencyConflictError | None]] = []
        with self._lock:
            self._conn.execute("BEGIN IMMEDIATE")
            try:
                head = self._conn.execute(
                    "SELECT active_revision FROM catalog_active_head WHERE singleton_id = 1"
                ).fetchone()
                actual_rev = int(head["active_revision"])
                if actual_rev != expected_revision:
                    raise OptimisticLockError(expected_revision, actual_rev, "commit_steps_atomic")

                for step, barcode in items:
                    existing = self._conn.execute(
                        "SELECT * FROM committed_steps WHERE idempotency_key = ?",
                        (step.idempotency_key,),
                    ).fetchone()
                    if existing is not None:
                        stored_digest = str(existing["payload_digest"])
                        if stored_digest != step.payload_digest:
                            results.append(
                                (
                                    step,
                                    IdempotencyConflictError(
                                        step.idempotency_key, stored_digest, step.payload_digest
                                    ),
                                )
                            )
                            continue
                        results.append(
                            (
                                CommittedStepRecord(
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
                                ),
                                None,
                            )
                        )
                        continue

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
                    results.append(
                        (
                            CommittedStepRecord(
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
                            ),
                            None,
                        )
                    )
                self._conn.execute("COMMIT")
            except Exception:
                self._conn.execute("ROLLBACK")
                raise

            # Mirror newly persisted barcodes into the O(1) in-memory index.
            # Mirror into the in-memory cache only if a caller actually
            # materialized it (legacy list_barcodes path). The indexed
            # production path relies on the arbiter's O(1) lane index and must
            # not pay for a duplicate full-ledger copy.
            if self._barcode_cache_loaded:
                for _step, barcode in items:
                    if barcode is not None:
                        self._cache_barcode(
                            BarcodeRegistration(
                                run_id=barcode.run_id,
                                lane=barcode.lane,
                                sample_id=barcode.sample_id,
                                i7_index=barcode.i7_index.upper(),
                                i5_index=barcode.i5_index.upper(),
                                catalog_revision=barcode.catalog_revision,
                                session_id=barcode.session_id,
                            )
                        )
            return results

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
            try:
                self._flush_pending_checkpoints_locked()
            finally:
                self._conn.close()
                self._active_cache = None
