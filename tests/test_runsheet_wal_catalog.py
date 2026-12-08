from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from seq_bioflow_parser.runsheet_wal_catalog import (
    BarcodeRegistration,
    CommittedStepRecord,
    IdempotencyConflictError,
    OptimisticLockError,
    RunsheetWalCatalog,
    SessionCheckpointRecord,
    VersionNotFoundError,
)


class TestRunsheetWalCatalog(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.db_path = Path(self._tmp.name) / "catalog.db"
        self.catalog = RunsheetWalCatalog(self.db_path)

    def tearDown(self) -> None:
        self.catalog.close()
        self._tmp.cleanup()

    def test_wal_mode_enabled_and_initial_genome_catalog_seeded(self) -> None:
        self.assertEqual(self.catalog.journal_mode(), "wal")
        active = self.catalog.get_active_catalog()
        self.assertEqual(active.revision, 1)
        self.assertEqual(active.genome_version, "GRCh38.p14")
        self.assertEqual(active.min_hamming_distance, 2)
        self.assertIn("bwa_mem", active.allowed_tools)

    def test_optimistic_lock_conflict_and_idempotent_commit_deduplication(self) -> None:
        rev2 = self.catalog.publish_catalog_version(
            expected_revision=1,
            genome_version="T2T-CHM13v2.0",
            index_checksum="sha256:chm13v2",
        )
        self.assertEqual(rev2.revision, 2)

        # Stale concurrent writer expecting revision 1 must fail with OptimisticLockError.
        with self.assertRaises(OptimisticLockError) as ctx:
            self.catalog.publish_catalog_version(
                expected_revision=1,
                genome_version="GRCh38.p15",
                index_checksum="sha256:stale",
            )
        self.assertEqual(ctx.exception.expected_revision, 1)
        self.assertEqual(ctx.exception.actual_revision, 2)

        step = CommittedStepRecord(
            idempotency_key="RUN-01:2:align_lane1",
            session_id="sess-1",
            run_id="RUN-01",
            step_seq=2,
            step_name="align_lane1",
            stage="align",
            sample_id="SMP-1",
            genome_version="T2T-CHM13v2.0",
            catalog_revision=2,
            payload_digest="e" * 64,
            payload_json='{"stage":"align"}',
        )
        bc = BarcodeRegistration(
            run_id="RUN-01",
            lane=1,
            sample_id="SMP-1",
            i7_index="ATCGTTCG",
            i5_index="GCTAAGTC",
            catalog_revision=2,
            session_id="sess-1",
        )
        first = self.catalog.commit_step_atomic(step, expected_revision=2, barcode=bc)
        self.assertFalse(first.replayed)
        second = self.catalog.commit_step_atomic(step, expected_revision=2, barcode=bc)
        self.assertTrue(second.replayed)
        self.assertEqual(len(self.catalog.list_committed_steps("RUN-01")), 1)
        self.assertEqual(len(self.catalog.list_barcodes(lane=1)), 1)

    def test_catalog_rollback_restores_policy_and_advances_monotonic_revision(self) -> None:
        self.catalog.publish_catalog_version(
            expected_revision=1,
            genome_version="T2T-CHM13v2.0",
            index_checksum="sha256:chm13",
            min_hamming_distance=3,
        )
        rolled = self.catalog.rollback_catalog_version(target_revision=1, expected_revision=2)
        self.assertEqual(rolled.revision, 3)
        self.assertEqual(rolled.genome_version, "GRCh38.p14")
        self.assertEqual(rolled.min_hamming_distance, 2)
        self.assertEqual(rolled.rollback_from, 1)
        self.assertEqual(len(self.catalog.list_catalog_history()), 3)

        with self.assertRaises(VersionNotFoundError):
            self.catalog.rollback_catalog_version(target_revision=99, expected_revision=3)

    def test_idempotency_conflict_with_altered_digest_raises(self) -> None:
        s1 = CommittedStepRecord(
            idempotency_key="RUN-X:1:align",
            session_id="s1",
            run_id="RUN-X",
            step_seq=1,
            step_name="align",
            stage="align",
            sample_id="SMP-X",
            genome_version="GRCh38.p14",
            catalog_revision=1,
            payload_digest="1" * 64,
            payload_json="{}",
        )
        self.catalog.commit_step_atomic(s1, expected_revision=1)
        s2 = CommittedStepRecord(
            idempotency_key="RUN-X:1:align",
            session_id="s2",
            run_id="RUN-X",
            step_seq=1,
            step_name="align",
            stage="align",
            sample_id="SMP-X",
            genome_version="GRCh38.p14",
            catalog_revision=1,
            payload_digest="2" * 64,
            payload_json='{"tampered":true}',
        )
        with self.assertRaises(IdempotencyConflictError):
            self.catalog.commit_step_atomic(s2, expected_revision=1)

    def test_atomic_commit_rejects_stale_expected_revision(self) -> None:
        self.catalog.publish_catalog_version(1, "T2T-CHM13v2.0", "sha256:v2")
        stale = CommittedStepRecord(
            idempotency_key="RUN-S:1:align",
            session_id="s-old",
            run_id="RUN-S",
            step_seq=1,
            step_name="align",
            stage="align",
            sample_id="SMP-S",
            genome_version="GRCh38.p14",
            catalog_revision=1,
            payload_digest="3" * 64,
            payload_json="{}",
        )
        with self.assertRaises(OptimisticLockError):
            self.catalog.commit_step_atomic(stale, expected_revision=1)
        self.assertEqual(len(self.catalog.list_committed_steps("RUN-S")), 0)

    def test_barcode_ledger_and_session_checkpoint_persistence(self) -> None:
        self.catalog.register_barcode(
            BarcodeRegistration("RUN-B", 4, "SMP-B", "acgtacgt", "tgcatgca", 1, "s-b")
        )
        self.catalog.upsert_session_checkpoint(
            SessionCheckpointRecord("s-b", "RUN-B", 1, "GRCh38.p14", 512, 4, "ACTIVE", "")
        )
        self.catalog.close()

        reopened = RunsheetWalCatalog(self.db_path)
        try:
            bcs = reopened.list_barcodes(lane=4)
            self.assertEqual(len(bcs), 1)
            self.assertEqual(bcs[0].i7_index, "ACGTACGT")
            ckpt = reopened.get_session_checkpoint("s-b")
            self.assertIsNotNone(ckpt)
            assert ckpt is not None
            self.assertEqual(ckpt.bytes_consumed, 512)
        finally:
            reopened.close()
        self.catalog = RunsheetWalCatalog(self.db_path)

    def test_fence_stale_sessions_marks_only_outdated_active_checkpoints(self) -> None:
        self.catalog.upsert_session_checkpoint(
            SessionCheckpointRecord("s-rev1", "R1", 1, "GRCh38.p14", 10, 1, "ACTIVE", "")
        )
        self.catalog.upsert_session_checkpoint(
            SessionCheckpointRecord("s-closed", "R2", 1, "GRCh38.p14", 20, 2, "CLOSED", "")
        )
        self.catalog.upsert_session_checkpoint(
            SessionCheckpointRecord("s-rev2", "R3", 2, "T2T-CHM13v2.0", 30, 1, "ACTIVE", "")
        )
        fenced = self.catalog.fence_stale_sessions(active_revision=2)
        self.assertEqual(fenced, ["s-rev1"])
        self.assertEqual(self.catalog.get_session_checkpoint("s-rev1").status, "FENCED_STALE")
        self.assertEqual(self.catalog.get_session_checkpoint("s-closed").status, "CLOSED")
        self.assertEqual(self.catalog.get_session_checkpoint("s-rev2").status, "ACTIVE")


if __name__ == "__main__":
    unittest.main()
