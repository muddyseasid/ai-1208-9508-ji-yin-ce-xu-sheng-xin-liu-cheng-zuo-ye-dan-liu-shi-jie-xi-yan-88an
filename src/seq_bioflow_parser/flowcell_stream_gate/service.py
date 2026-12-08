from __future__ import annotations

import threading
from datetime import datetime, timezone

from seq_bioflow_parser.flowcell_stream_gate.contracts import (
    BufferBackpressureError,
    GatePolicyConfig,
    SessionAlreadyExistsError,
    SessionCapacityError,
    SessionNotFoundError,
    StaleSessionVersionError,
    StreamGateError,
    StreamSessionSnapshot,
    StreamSessionState,
)
from seq_bioflow_parser.runsheet_wal_catalog.contracts import (
    CatalogPolicySnapshot,
    SessionCheckpointRecord,
)
from seq_bioflow_parser.runsheet_wal_catalog.service import RunsheetWalCatalog


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


class BoundedCursorBuffer:
    """Cursor-based bytearray stream buffer with amortized O(1) drain and bounded compaction."""

    def __init__(self, max_bytes: int, compact_threshold: int = 8192) -> None:
        self._buf = bytearray()
        self._cursor = 0
        self._max_bytes = max_bytes
        self._compact_threshold = compact_threshold
        self._compactions = 0

    @property
    def pending_bytes(self) -> int:
        return len(self._buf) - self._cursor

    @property
    def backing_capacity(self) -> int:
        return len(self._buf)

    @property
    def compactions(self) -> int:
        return self._compactions

    def can_accept(self, incoming_len: int) -> bool:
        return self.pending_bytes + incoming_len <= self._max_bytes

    def append(self, data: bytes | bytearray | memoryview) -> int:
        incoming_len = len(data)
        if incoming_len == 0:
            return 0
        if not self.can_accept(incoming_len):
            raise ValueError(
                f"Buffer limit {self._max_bytes} exceeded with {self.pending_bytes}+{incoming_len}"
            )
        if self._cursor > 0 and self._cursor == len(self._buf):
            self._buf.clear()
            self._cursor = 0
        self._buf.extend(data)
        return incoming_len

    def drain(self, max_bytes: int | None = None) -> bytes:
        avail = self.pending_bytes
        if avail <= 0:
            return b""
        take = avail if max_bytes is None else min(avail, max(0, max_bytes))
        if take == 0:
            return b""
        start = self._cursor
        end = start + take
        out = bytes(self._buf[start:end])
        self._cursor = end
        self._maybe_compact()
        return out

    def clear(self) -> int:
        dropped = self.pending_bytes
        self._buf.clear()
        self._cursor = 0
        return dropped

    def _maybe_compact(self) -> None:
        if self._cursor == len(self._buf):
            self._buf.clear()
            self._cursor = 0
            self._compactions += 1
        elif self._cursor >= self._compact_threshold and self._cursor * 2 >= len(self._buf):
            del self._buf[: self._cursor]
            self._cursor = 0
            self._compactions += 1


class _ManagedSession:
    def __init__(
        self,
        session_id: str,
        run_id: str,
        bound_catalog: CatalogPolicySnapshot,
        config: GatePolicyConfig,
    ) -> None:
        self.session_id = session_id
        self.run_id = run_id
        self.bound_catalog = bound_catalog
        self.state = StreamSessionState.ACTIVE
        self.buffer = BoundedCursorBuffer(
            max_bytes=config.max_session_buffer_bytes,
            compact_threshold=config.compact_threshold_bytes,
        )
        self.total_bytes_ingested = 0
        self.total_bytes_drained = 0
        self.chunks_received = 0
        self.last_step_seq = 0

    def snapshot(self) -> StreamSessionSnapshot:
        return StreamSessionSnapshot(
            session_id=self.session_id,
            run_id=self.run_id,
            bound_revision=self.bound_catalog.revision,
            bound_genome_version=self.bound_catalog.genome_version,
            state=self.state,
            pending_bytes=self.buffer.pending_bytes,
            total_bytes_ingested=self.total_bytes_ingested,
            total_bytes_drained=self.total_bytes_drained,
            chunks_received=self.chunks_received,
            compactions=self.buffer.compactions,
            last_step_seq=self.last_step_seq,
        )


class FlowcellStreamGate:
    """Multi-session sequencing runsheet ingress with version locking and bounded backpressure."""

    def __init__(
        self,
        catalog: RunsheetWalCatalog,
        config: GatePolicyConfig | None = None,
    ) -> None:
        self._catalog = catalog
        self._config = config or GatePolicyConfig()
        self._config.validate()
        self._lock = threading.RLock()
        self._sessions: dict[str, _ManagedSession] = {}
        self._global_pending_bytes = 0

    @property
    def config(self) -> GatePolicyConfig:
        return self._config

    @property
    def global_pending_bytes(self) -> int:
        with self._lock:
            return self._global_pending_bytes

    def open_session(self, session_id: str, run_id: str) -> StreamSessionSnapshot:
        with self._lock:
            if session_id in self._sessions:
                raise SessionAlreadyExistsError(f"Session {session_id} already exists")
            active_count = sum(
                1 for s in self._sessions.values() if s.state == StreamSessionState.ACTIVE
            )
            if active_count >= self._config.max_active_sessions:
                raise SessionCapacityError(
                    f"Active session capacity reached ({self._config.max_active_sessions})"
                )
            catalog_snapshot = self._catalog.get_active_catalog()
            managed = _ManagedSession(session_id, run_id, catalog_snapshot, self._config)
            self._sessions[session_id] = managed
            self._persist_checkpoint(managed)
            return managed.snapshot()

    def get_session(self, session_id: str) -> StreamSessionSnapshot:
        with self._lock:
            return self._require_session(session_id).snapshot()

    def get_bound_catalog(self, session_id: str) -> CatalogPolicySnapshot:
        with self._lock:
            return self._require_session(session_id).bound_catalog

    def list_sessions(self) -> list[StreamSessionSnapshot]:
        with self._lock:
            return [s.snapshot() for s in self._sessions.values()]

    def ingest_chunk(self, session_id: str, chunk: bytes | bytearray | memoryview) -> int:
        raw = bytes(chunk)
        with self._lock:
            session = self._require_session(session_id)
            if session.state == StreamSessionState.CLOSED:
                raise StreamGateError(f"Session {session_id} is closed")
            active = self._catalog.get_active_catalog()
            if session.state == StreamSessionState.FENCED_STALE or (
                session.bound_catalog.revision != active.revision
            ):
                self._fence_session_locked(session)
                raise StaleSessionVersionError(
                    session_id=session_id,
                    bound_revision=session.bound_catalog.revision,
                    active_revision=active.revision,
                )

            incoming_len = len(raw)
            if not session.buffer.can_accept(incoming_len):
                raise BufferBackpressureError(
                    session_id=session_id,
                    pending_bytes=session.buffer.pending_bytes,
                    incoming_bytes=incoming_len,
                    limit_bytes=self._config.max_session_buffer_bytes,
                    scope="session",
                )
            if self._global_pending_bytes + incoming_len > self._config.max_total_buffer_bytes:
                raise BufferBackpressureError(
                    session_id=session_id,
                    pending_bytes=self._global_pending_bytes,
                    incoming_bytes=incoming_len,
                    limit_bytes=self._config.max_total_buffer_bytes,
                    scope="global",
                )

            accepted = session.buffer.append(raw)
            self._global_pending_bytes += accepted
            session.total_bytes_ingested += accepted
            session.chunks_received += 1
            return accepted

    def drain_chunk(self, session_id: str, max_bytes: int | None = None) -> bytes:
        with self._lock:
            session = self._require_session(session_id)
            drained = session.buffer.drain(max_bytes)
            if drained:
                self._global_pending_bytes -= len(drained)
                session.total_bytes_drained += len(drained)
                self._persist_checkpoint(session)
            return drained

    def check_session_freshness(self, session_id: str) -> tuple[bool, int, int]:
        with self._lock:
            session = self._require_session(session_id)
            active = self._catalog.get_active_catalog()
            if session.bound_catalog.revision != active.revision:
                self._fence_session_locked(session)
                return False, session.bound_catalog.revision, active.revision
            return session.state == StreamSessionState.ACTIVE, session.bound_catalog.revision, active.revision

    def fence_stale_sessions(self) -> list[str]:
        with self._lock:
            active = self._catalog.get_active_catalog()
            fenced: set[str] = set(self._catalog.fence_stale_sessions(active.revision))
            for session in self._sessions.values():
                if (
                    session.state == StreamSessionState.ACTIVE
                    and session.bound_catalog.revision != active.revision
                ):
                    self._fence_session_locked(session)
                    fenced.add(session.session_id)
            return sorted(fenced)

    def record_step_progress(self, session_id: str, last_step_seq: int) -> None:
        with self._lock:
            session = self._require_session(session_id)
            session.last_step_seq = max(session.last_step_seq, last_step_seq)
            # Coalesced checkpoint write: the catalog flushes on a time
            # throttle and close_session() forces the final resume cursor, so
            # the per-step path avoids an immediate SQLite transaction.
            self._persist_checkpoint(session)

    def close_session(self, session_id: str) -> StreamSessionSnapshot:
        with self._lock:
            session = self._require_session(session_id)
            dropped = session.buffer.clear()
            self._global_pending_bytes -= dropped
            if session.state == StreamSessionState.ACTIVE:
                session.state = StreamSessionState.CLOSED
            self._persist_checkpoint(session)
            # Force the coalesced final checkpoint (and any other dirty ones)
            # onto disk so post-close checkpoint reads observe the end state.
            self._catalog.flush_checkpoints()
            return session.snapshot()

    def _require_session(self, session_id: str) -> _ManagedSession:
        session = self._sessions.get(session_id)
        if session is None:
            raise SessionNotFoundError(f"Unknown stream session: {session_id}")
        return session

    def _fence_session_locked(self, session: _ManagedSession) -> None:
        dropped = session.buffer.clear()
        self._global_pending_bytes -= dropped
        session.state = StreamSessionState.FENCED_STALE
        self._persist_checkpoint(session)

    def _persist_checkpoint(self, session: _ManagedSession) -> None:
        self._catalog.upsert_session_checkpoint(
            SessionCheckpointRecord(
                session_id=session.session_id,
                run_id=session.run_id,
                bound_revision=session.bound_catalog.revision,
                bound_genome_version=session.bound_catalog.genome_version,
                bytes_consumed=session.total_bytes_drained,
                last_step_seq=session.last_step_seq,
                status=session.state.value,
                updated_at=_utc_now(),
            )
        )
