from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any


class StreamGateError(Exception):
    """Base error for flowcell stream gate operations."""


class SessionNotFoundError(StreamGateError):
    """Raised when an operation references an unknown session ID."""


class SessionAlreadyExistsError(StreamGateError):
    """Raised when opening a session with an existing ID."""


class SessionCapacityError(StreamGateError):
    """Raised when the maximum concurrent active session limit is reached."""


class BufferBackpressureError(StreamGateError):
    """Raised when incoming bytes exceed per-session or global memory bounds."""

    def __init__(
        self,
        session_id: str,
        pending_bytes: int,
        incoming_bytes: int,
        limit_bytes: int,
        scope: str = "session",
    ) -> None:
        self.session_id = session_id
        self.pending_bytes = pending_bytes
        self.incoming_bytes = incoming_bytes
        self.limit_bytes = limit_bytes
        self.scope = scope
        super().__init__(
            f"Backpressure limit exceeded ({scope}) for session {session_id}: "
            f"pending={pending_bytes} + incoming={incoming_bytes} > limit={limit_bytes}"
        )


class StaleSessionVersionError(StreamGateError):
    """Raised when a session's bound genome catalog revision lags behind active catalog head."""

    def __init__(self, session_id: str, bound_revision: int, active_revision: int) -> None:
        self.session_id = session_id
        self.bound_revision = bound_revision
        self.active_revision = active_revision
        super().__init__(
            f"Session {session_id} bound to stale catalog revision {bound_revision} "
            f"(active revision is {active_revision})"
        )


class StreamSessionState(str, Enum):
    ACTIVE = "ACTIVE"
    FENCED_STALE = "FENCED_STALE"
    CLOSED = "CLOSED"


@dataclass(frozen=True, slots=True)
class GatePolicyConfig:
    max_session_buffer_bytes: int = 65536
    max_total_buffer_bytes: int = 1048576
    compact_threshold_bytes: int = 8192
    max_active_sessions: int = 128

    def validate(self) -> None:
        if self.max_session_buffer_bytes <= 0:
            raise ValueError("max_session_buffer_bytes must be positive")
        if self.max_total_buffer_bytes < self.max_session_buffer_bytes:
            raise ValueError("max_total_buffer_bytes must be >= max_session_buffer_bytes")
        if self.compact_threshold_bytes <= 0:
            raise ValueError("compact_threshold_bytes must be positive")
        if self.max_active_sessions <= 0:
            raise ValueError("max_active_sessions must be positive")


@dataclass(frozen=True, slots=True)
class StreamSessionSnapshot:
    session_id: str
    run_id: str
    bound_revision: int
    bound_genome_version: str
    state: StreamSessionState
    pending_bytes: int
    total_bytes_ingested: int
    total_bytes_drained: int
    chunks_received: int
    compactions: int
    last_step_seq: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "session_id": self.session_id,
            "run_id": self.run_id,
            "bound_revision": self.bound_revision,
            "bound_genome_version": self.bound_genome_version,
            "state": self.state.value,
            "pending_bytes": self.pending_bytes,
            "total_bytes_ingested": self.total_bytes_ingested,
            "total_bytes_drained": self.total_bytes_drained,
            "chunks_received": self.chunks_received,
            "compactions": self.compactions,
            "last_step_seq": self.last_step_seq,
        }
