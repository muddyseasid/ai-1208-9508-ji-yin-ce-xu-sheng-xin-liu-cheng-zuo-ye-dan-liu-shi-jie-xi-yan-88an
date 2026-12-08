from __future__ import annotations

import json
import random
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from seq_bioflow_parser.bio_pipeline_fsm import (
    BioPipelineStateMachine,
    FsmConfig,
    PipelineStepFrame,
    StepFaultEvent,
)
from seq_bioflow_parser.batch_admission_scheduler import (
    BatchAdmissionScheduler,
    BatchArbitrationResult,
)
from seq_bioflow_parser.contamination_shield import ContaminationShield
from seq_bioflow_parser.flowcell_stream_gate import (
    FlowcellStreamGate,
    GatePolicyConfig,
    SessionNotFoundError,
    StaleSessionVersionError,
    StreamSessionSnapshot,
)
from seq_bioflow_parser.indent_tag_lexer import IndentTagLexer, LexerLimits
from seq_bioflow_parser.job_commit_arbiter import (
    ArbiterDisposition,
    JobCommitArbiter,
    SessionCommitReport,
    StepArbitrationOutcome,
)
from seq_bioflow_parser.runsheet_wal_catalog import (
    CatalogPolicySnapshot,
    CommittedStepRecord,
    RunsheetWalCatalog,
)
from seq_bioflow_parser.tainted_step_jail import QuarantineTicket, TaintedStepJail
from seq_bioflow_parser.utf8_barcode_decoder import DecodeFault, IncrementalUtf8BarcodeDecoder


@dataclass(frozen=True, slots=True)
class FeedBatchResult:
    session_id: str
    bytes_ingested: int
    bytes_drained: int
    bom_stripped: bool
    decode_faults: tuple[DecodeFault, ...]
    outcomes: tuple[StepArbitrationOutcome, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "session_id": self.session_id,
            "bytes_ingested": self.bytes_ingested,
            "bytes_drained": self.bytes_drained,
            "bom_stripped": self.bom_stripped,
            "decode_fault_count": len(self.decode_faults),
            "decode_faults": [f.to_dict() for f in self.decode_faults],
            "early_emitted": [
                o.to_dict() for o in self.outcomes if o.disposition == ArbiterDisposition.EARLY_EMITTED
            ],
            "buffered_pending": [
                o.to_dict() for o in self.outcomes if o.disposition == ArbiterDisposition.BUFFERED_PENDING
            ],
            "quarantined": [
                o.to_dict()
                for o in self.outcomes
                if o.disposition in (ArbiterDisposition.QUARANTINED, ArbiterDisposition.FENCED_STALE)
            ],
        }


class _SessionRuntime:
    def __init__(
        self,
        session_id: str,
        run_id: str,
        bound_catalog: CatalogPolicySnapshot,
        lexer_limits: LexerLimits,
        fsm_config: FsmConfig,
    ) -> None:
        self.session_id = session_id
        self.run_id = run_id
        self.bound_catalog = bound_catalog
        self.decoder = IncrementalUtf8BarcodeDecoder(strip_leading_bom=True)
        self.lexer = IndentTagLexer(limits=lexer_limits)
        self.fsm = BioPipelineStateMachine(config=fsm_config)
        self.decode_faults: list[DecodeFault] = []
        self.finished = False


def load_defaults_config() -> dict[str, Any]:
    config_path = Path(__file__).resolve().parents[2] / "config" / "defaults.json"
    if config_path.is_file():
        return json.loads(config_path.read_text(encoding="utf-8"))
    return {}


class BioflowRunsheetEngine:
    """End-to-end streaming bioinformatics runsheet parser, contamination shield, and WAL arbiter."""

    def __init__(
        self,
        data_dir: str | Path,
        gate_config: GatePolicyConfig | None = None,
        lexer_limits: LexerLimits | None = None,
        fsm_config: FsmConfig | None = None,
    ) -> None:
        self.data_dir = Path(data_dir)
        self.data_dir.mkdir(parents=True, exist_ok=True)
        defaults = load_defaults_config()
        gate_defaults = defaults.get("stream_gate", {})
        parser_defaults = defaults.get("parser_limits", {})

        resolved_gate = gate_config or GatePolicyConfig(
            max_session_buffer_bytes=int(gate_defaults.get("max_session_buffer_bytes", 65536)),
            max_total_buffer_bytes=int(gate_defaults.get("max_total_buffer_bytes", 1048576)),
            compact_threshold_bytes=int(gate_defaults.get("compact_threshold_bytes", 8192)),
            max_active_sessions=int(gate_defaults.get("max_active_sessions", 128)),
        )
        self._lexer_limits = lexer_limits or LexerLimits(
            max_tool_args=int(parser_defaults.get("max_tool_args", 32)),
        )
        self._fsm_config = fsm_config or FsmConfig(
            max_nesting_depth=int(parser_defaults.get("max_nesting_depth", 8)),
        )

        self.catalog = RunsheetWalCatalog(self.data_dir / "runsheet_catalog.db")
        self.gate = FlowcellStreamGate(self.catalog, config=resolved_gate)
        self.shield = ContaminationShield(self.catalog)
        self.jail = TaintedStepJail(self.catalog)
        self.arbiter = JobCommitArbiter(self.catalog, self.shield, self.jail)
        # Concurrent batch admission arbiter for partially-reported dual-index
        # samples that arrive while later batches are already queued.
        self.batch_scheduler = BatchAdmissionScheduler()

        self._lock = threading.RLock()
        self._runtimes: dict[str, _SessionRuntime] = {}

    def admit_batch(
        self,
        batch_id: str,
        lane: int,
        sample_id: str,
        i7_index: str,
        i5_index: str,
    ) -> BatchArbitrationResult:
        """Register one sample claim and arbitrate the batch against the queue."""
        with self._lock:
            self.batch_scheduler.register(
                batch_id=batch_id,
                lane=lane,
                sample_id=sample_id,
                i7_index=i7_index,
                i5_index=i5_index,
            )
            return self.batch_scheduler.arbitrate_batch(batch_id)

    def seal_batch_admissions(self) -> BatchArbitrationResult:
        """Seal the admission window; partial dual-index claims are isolated."""
        with self._lock:
            return self.batch_scheduler.seal_pending()

    def open_session(self, session_id: str, run_id: str) -> StreamSessionSnapshot:
        with self._lock:
            snap = self.gate.open_session(session_id=session_id, run_id=run_id)
            bound_catalog = self.gate.get_bound_catalog(session_id)
            self._runtimes[session_id] = _SessionRuntime(
                session_id=session_id,
                run_id=run_id,
                bound_catalog=bound_catalog,
                lexer_limits=self._lexer_limits,
                fsm_config=self._fsm_config,
            )
            return snap

    def feed_chunk(self, session_id: str, chunk: bytes | bytearray) -> FeedBatchResult:
        with self._lock:
            rt = self._require_runtime(session_id)
            try:
                ingested = self.gate.ingest_chunk(session_id, chunk)
            except StaleSessionVersionError:
                active = self.catalog.get_active_catalog()
                self.arbiter.fence_stale_buffers(active.revision)
                raise

            drained = self.gate.drain_chunk(session_id)
            span = rt.decoder.feed(drained)
            if span.faults:
                rt.decode_faults.extend(span.faults)
            tokens = rt.lexer.feed_span(span)
            events = rt.fsm.feed_tokens(tokens)

            outcomes: list[StepArbitrationOutcome] = []
            max_step_seq = 0
            for event in events:
                if isinstance(event, PipelineStepFrame):
                    max_step_seq = max(max_step_seq, event.step_seq)
                    outcomes.append(
                        self.arbiter.submit_frame(
                            session_id=session_id,
                            run_id=rt.run_id,
                            frame=event,
                            bound_catalog=rt.bound_catalog,
                        )
                    )
                else:
                    max_step_seq = max(max_step_seq, event.step_seq)
                    outcomes.append(
                        self.arbiter.handle_fsm_fault(
                            session_id=session_id,
                            fault=event,
                            bound_catalog=rt.bound_catalog,
                        )
                    )
            if max_step_seq > 0:
                self.gate.record_step_progress(session_id, max_step_seq)

            return FeedBatchResult(
                session_id=session_id,
                bytes_ingested=ingested,
                bytes_drained=len(drained),
                bom_stripped=span.bom_stripped,
                decode_faults=span.faults,
                outcomes=tuple(outcomes),
            )

    def finish_session(self, session_id: str) -> dict[str, Any]:
        with self._lock:
            rt = self._require_runtime(session_id)
            if rt.finished:
                return {
                    "session_id": session_id,
                    "already_finished": True,
                    "session": self.gate.get_session(session_id).to_dict(),
                }

            eof_span = rt.decoder.flush()
            if eof_span.faults:
                rt.decode_faults.extend(eof_span.faults)
            tail_tokens = rt.lexer.feed_span(eof_span) + rt.lexer.flush()
            tail_events = rt.fsm.feed_tokens(tail_tokens)
            tail_events.extend(rt.fsm.finish(eof_truncated_utf8=bool(eof_span.faults)))

            tail_outcomes: list[StepArbitrationOutcome] = []
            for event in tail_events:
                if isinstance(event, PipelineStepFrame):
                    tail_outcomes.append(
                        self.arbiter.submit_frame(
                            session_id=session_id,
                            run_id=rt.run_id,
                            frame=event,
                            bound_catalog=rt.bound_catalog,
                        )
                    )
                else:
                    tail_outcomes.append(
                        self.arbiter.handle_fsm_fault(
                            session_id=session_id,
                            fault=event,
                            bound_catalog=rt.bound_catalog,
                        )
                    )

            commit_report: SessionCommitReport = self.arbiter.flush_and_commit_session(
                session_id=session_id,
                run_id=rt.run_id,
                bound_catalog=rt.bound_catalog,
            )
            rt.finished = True
            closed_snap = self.gate.close_session(session_id)
            jail_summary = self.jail.session_summary(session_id)
            return {
                "session": closed_snap.to_dict(),
                "bom_stripped": rt.decoder.bom_stripped,
                "decode_fault_count": len(rt.decode_faults),
                "decode_faults": [f.to_dict() for f in rt.decode_faults],
                "tail_outcomes": [o.to_dict() for o in tail_outcomes],
                "commit_report": commit_report.to_dict(),
                "early_events": [e.to_dict() for e in self.arbiter.list_early_events(session_id)],
                "jail_summary": jail_summary.to_dict(),
            }

    def publish_catalog_version(
        self,
        expected_revision: int,
        genome_version: str,
        index_checksum: str,
        **policy_overrides: Any,
    ) -> dict[str, Any]:
        with self._lock:
            snap = self.catalog.publish_catalog_version(
                expected_revision=expected_revision,
                genome_version=genome_version,
                index_checksum=index_checksum,
                **policy_overrides,
            )
            fenced_sessions = self.gate.fence_stale_sessions()
            fenced_buffers = self.arbiter.fence_stale_buffers(snap.revision)
            return {
                "catalog": snap.to_dict(),
                "fenced_sessions": fenced_sessions,
                "fenced_buffered_steps": {sid: len(tks) for sid, tks in fenced_buffers.items()},
            }

    def rollback_catalog_version(
        self, target_revision: int, expected_revision: int
    ) -> dict[str, Any]:
        with self._lock:
            snap = self.catalog.rollback_catalog_version(
                target_revision=target_revision,
                expected_revision=expected_revision,
            )
            fenced_sessions = self.gate.fence_stale_sessions()
            fenced_buffers = self.arbiter.fence_stale_buffers(snap.revision)
            return {
                "catalog": snap.to_dict(),
                "fenced_sessions": fenced_sessions,
                "fenced_buffered_steps": {sid: len(tks) for sid, tks in fenced_buffers.items()},
            }

    def parse_stream_isolated(self, payload: bytes, chunk_sizes: list[int]) -> dict[str, Any]:
        """Parse raw bytes with an isolated decoder -> lexer -> FSM stack using specified chunk sizes."""
        decoder = IncrementalUtf8BarcodeDecoder(strip_leading_bom=True)
        lexer = IndentTagLexer(limits=self._lexer_limits)
        fsm = BioPipelineStateMachine(config=self._fsm_config)

        frames: list[dict[str, Any]] = []
        faults: list[dict[str, Any]] = []
        decode_faults: list[dict[str, Any]] = []
        pos = 0
        idx = 0
        total = len(payload)
        while pos < total:
            size = chunk_sizes[idx % len(chunk_sizes)] if chunk_sizes else total
            size = max(1, size)
            piece = payload[pos : pos + size]
            pos += len(piece)
            idx += 1
            span = decoder.feed(piece)
            decode_faults.extend(f.to_dict() for f in span.faults)
            for evt in fsm.feed_tokens(lexer.feed_span(span)):
                if isinstance(evt, PipelineStepFrame):
                    frames.append(evt.to_dict())
                else:
                    faults.append(evt.to_dict())

        eof_span = decoder.flush()
        decode_faults.extend(f.to_dict() for f in eof_span.faults)
        tail_tokens = lexer.feed_span(eof_span) + lexer.flush()
        for evt in fsm.feed_tokens(tail_tokens) + fsm.finish(eof_truncated_utf8=bool(eof_span.faults)):
            if isinstance(evt, PipelineStepFrame):
                frames.append(evt.to_dict())
            else:
                faults.append(evt.to_dict())

        return {
            "bom_stripped": decoder.bom_stripped,
            "decode_faults": decode_faults,
            "frames": frames,
            "faults": faults,
        }

    def verify_split_equivalence(self, payload: bytes, seed: int = 42) -> dict[str, Any]:
        rng = random.Random(seed)
        random_chunks = [rng.randint(1, 17) for _ in range(max(16, len(payload) // 3 + 4))]
        whole = self.parse_stream_isolated(payload, [max(1, len(payload))])
        single_byte = self.parse_stream_isolated(payload, [1])
        random_split = self.parse_stream_isolated(payload, random_chunks)
        equal = whole == single_byte == random_split
        return {
            "equivalent": equal,
            "payload_bytes": len(payload),
            "frames_count": len(whole["frames"]),
            "faults_count": len(whole["faults"]),
            "decode_faults_count": len(whole["decode_faults"]),
            "bom_stripped": whole["bom_stripped"],
        }

    def list_committed_runsheets(
        self, run_id: str | None = None, limit: int = 200
    ) -> list[CommittedStepRecord]:
        return self.catalog.list_committed_steps(run_id=run_id, limit=limit)

    def list_quarantine_tickets(
        self, session_id: str | None = None, limit: int = 200
    ) -> list[QuarantineTicket]:
        return self.jail.list_tickets(session_id=session_id, limit=limit)

    def _require_runtime(self, session_id: str) -> _SessionRuntime:
        rt = self._runtimes.get(session_id)
        if rt is None:
            raise SessionNotFoundError(f"Unknown stream session: {session_id}")
        return rt

    def close(self) -> None:
        self.catalog.close()
