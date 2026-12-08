from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from seq_bioflow_parser.flowcell_stream_gate import (
    BoundedCursorBuffer,
    BufferBackpressureError,
    FlowcellStreamGate,
    GatePolicyConfig,
    SessionAlreadyExistsError,
    SessionCapacityError,
    StaleSessionVersionError,
    StreamSessionState,
)
from seq_bioflow_parser.runsheet_wal_catalog import RunsheetWalCatalog


class TestFlowcellStreamGate(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.db_path = Path(self._tmp.name) / "gate_test.db"
        self.catalog = RunsheetWalCatalog(self.db_path)

    def tearDown(self) -> None:
        self.catalog.close()
        self._tmp.cleanup()

    def test_open_session_locks_active_catalog_revision(self) -> None:
        gate = FlowcellStreamGate(self.catalog)
        snap = gate.open_session("sess-01", "RUN-01")
        self.assertEqual(snap.bound_revision, 1)
        self.assertEqual(snap.bound_genome_version, "GRCh38.p14")
        self.assertEqual(snap.state, StreamSessionState.ACTIVE)
        bound = gate.get_bound_catalog("sess-01")
        self.assertEqual(bound.revision, 1)

    def test_bounded_buffer_backpressure_and_truncated_eof_handling(self) -> None:
        cfg = GatePolicyConfig(
            max_session_buffer_bytes=64,
            max_total_buffer_bytes=128,
            compact_threshold_bytes=16,
            max_active_sessions=4,
        )
        gate = FlowcellStreamGate(self.catalog, config=cfg)
        gate.open_session("sess-bp", "RUN-BP")

        self.assertEqual(gate.ingest_chunk("sess-bp", b"a" * 40), 40)
        with self.assertRaises(BufferBackpressureError) as ctx:
            gate.ingest_chunk("sess-bp", b"b" * 30)
        self.assertEqual(ctx.exception.scope, "session")
        self.assertEqual(gate.get_session("sess-bp").pending_bytes, 40)

        # Drain partial chunk, accept remaining, and confirm close drops truncated residual bytes cleanly.
        drained = gate.drain_chunk("sess-bp", max_bytes=24)
        self.assertEqual(len(drained), 24)
        self.assertEqual(gate.ingest_chunk("sess-bp", b"---step: tail_trunc"), 19)
        closed = gate.close_session("sess-bp")
        self.assertEqual(closed.state, StreamSessionState.CLOSED)
        self.assertEqual(closed.pending_bytes, 0)
        self.assertEqual(gate.global_pending_bytes, 0)

    def test_global_buffer_backpressure_across_concurrent_sessions(self) -> None:
        cfg = GatePolicyConfig(
            max_session_buffer_bytes=80,
            max_total_buffer_bytes=100,
            compact_threshold_bytes=16,
            max_active_sessions=4,
        )
        gate = FlowcellStreamGate(self.catalog, config=cfg)
        gate.open_session("s1", "RUN-1")
        gate.open_session("s2", "RUN-2")
        gate.ingest_chunk("s1", b"x" * 70)
        with self.assertRaises(BufferBackpressureError) as ctx:
            gate.ingest_chunk("s2", b"y" * 40)
        self.assertEqual(ctx.exception.scope, "global")
        self.assertEqual(gate.global_pending_bytes, 70)

    def test_cursor_buffer_compacts_without_quadratic_retention(self) -> None:
        ring = BoundedCursorBuffer(max_bytes=1024, compact_threshold=64)
        for _ in range(20):
            ring.append(b"0123456789abcdef" * 4)
            out = ring.drain(48)
            self.assertEqual(len(out), 48)
        self.assertGreater(ring.compactions, 0)
        self.assertLessEqual(ring.backing_capacity, 1024)
        remaining = ring.drain()
        self.assertEqual(len(remaining), 20 * 16)
        self.assertEqual(ring.pending_bytes, 0)

    def test_catalog_upgrade_fences_stale_session_and_drops_buffer(self) -> None:
        gate = FlowcellStreamGate(self.catalog)
        gate.open_session("sess-old", "RUN-OLD")
        gate.ingest_chunk("sess-old", b"---step: hdr\nstage: header\n")

        self.catalog.publish_catalog_version(
            expected_revision=1,
            genome_version="T2T-CHM13v2.0",
            index_checksum="sha256:chm13",
        )
        fenced = gate.fence_stale_sessions()
        self.assertIn("sess-old", fenced)
        self.assertEqual(gate.get_session("sess-old").state, StreamSessionState.FENCED_STALE)
        self.assertEqual(gate.get_session("sess-old").pending_bytes, 0)
        self.assertEqual(gate.global_pending_bytes, 0)

        with self.assertRaises(StaleSessionVersionError):
            gate.ingest_chunk("sess-old", b"more data")

    def test_session_capacity_and_duplicate_id_rejected(self) -> None:
        cfg = GatePolicyConfig(max_active_sessions=2)
        gate = FlowcellStreamGate(self.catalog, config=cfg)
        gate.open_session("s1", "R1")
        with self.assertRaises(SessionAlreadyExistsError):
            gate.open_session("s1", "R1")
        gate.open_session("s2", "R2")
        with self.assertRaises(SessionCapacityError):
            gate.open_session("s3", "R3")

    def test_checkpoint_persists_drained_bytes_and_step_progress(self) -> None:
        gate = FlowcellStreamGate(self.catalog)
        gate.open_session("s-ckpt", "RUN-CKPT")
        gate.ingest_chunk("s-ckpt", b"abcdef1234")
        gate.drain_chunk("s-ckpt", max_bytes=6)
        gate.record_step_progress("s-ckpt", 3)

        ckpt = self.catalog.get_session_checkpoint("s-ckpt")
        self.assertIsNotNone(ckpt)
        assert ckpt is not None
        self.assertEqual(ckpt.bytes_consumed, 6)
        self.assertEqual(ckpt.last_step_seq, 3)
        self.assertEqual(ckpt.bound_revision, 1)


if __name__ == "__main__":
    unittest.main()
