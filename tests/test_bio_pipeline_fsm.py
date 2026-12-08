from __future__ import annotations

import unittest

from seq_bioflow_parser.bio_pipeline_fsm import (
    BioPipelineStateMachine,
    FsmConfig,
    FsmFaultCode,
    PipelineStage,
    PipelineStepFrame,
    StepFaultEvent,
)
from seq_bioflow_parser.indent_tag_lexer import IndentTagLexer


def _run_fsm(text: str, config: FsmConfig | None = None, eof_truncated_utf8: bool = False):
    lex = IndentTagLexer()
    fsm = BioPipelineStateMachine(config=config)
    tokens = lex.feed_text(text) + lex.flush()
    events = fsm.feed_tokens(tokens) + fsm.finish(eof_truncated_utf8=eof_truncated_utf8)
    return fsm, events


class TestBioPipelineFsm(unittest.TestCase):
    def test_valid_full_pipeline_lifecycle_and_nested_params(self) -> None:
        script = (
            "---step: hdr\n"
            "stage: header\n"
            "ref_genome: GRCh38.p14\n"
            "---step: qc1\n"
            "stage: qc\n"
            "sample_id: S1\n"
            "---step: align1\n"
            "stage: align\n"
            "sample_id: S1\n"
            "params:\n"
            "  threads: 8\n"
            "  regions:\n"
            "    - chr1\n"
            "    - chr2\n"
            "@bwa_mem(ref=\"GRCh38.p14\", threads=8)\n"
            "---step: call1\n"
            "stage: variant_call\n"
            "sample_id: S1\n"
            "---step: ann1\n"
            "stage: annotation\n"
            "sample_id: S1\n"
            "---step: ship1\n"
            "stage: dispatch\n"
            "sample_id: S1\n"
        )
        fsm, events = _run_fsm(script)
        self.assertEqual(len(events), 6)
        self.assertTrue(all(isinstance(e, PipelineStepFrame) for e in events))
        self.assertEqual(fsm.current_stage, PipelineStage.DISPATCH)
        align_frame = events[2]
        assert isinstance(align_frame, PipelineStepFrame)
        self.assertEqual(align_frame.fields["params"]["regions"], ["chr1", "chr2"])
        self.assertEqual(len(align_frame.tool_calls), 1)

    def test_illegal_transition_excessive_nesting_and_resync_recovery(self) -> None:
        script = (
            "---step: qc_start\n"
            "stage: qc\n"
            "sample_id: S1\n"
            "---step: illegal_skip_align\n"
            "stage: variant_call\n"
            "sample_id: S1\n"
            "---step: over_nested\n"
            "stage: align\n"
            "l1:\n"
            "  l2:\n"
            "    l3:\n"
            "      l4:\n"
            "        leaf: 99\n"
            "---step: valid_align_after_recovery\n"
            "stage: align\n"
            "sample_id: S1\n"
        )
        fsm, events = _run_fsm(script, config=FsmConfig(max_nesting_depth=3))
        self.assertEqual(len(events), 4)
        self.assertIsInstance(events[0], PipelineStepFrame)
        self.assertIsInstance(events[1], StepFaultEvent)
        self.assertIsInstance(events[2], StepFaultEvent)
        self.assertIsInstance(events[3], PipelineStepFrame)

        assert isinstance(events[1], StepFaultEvent)
        assert isinstance(events[2], StepFaultEvent)
        self.assertEqual(events[1].fault_code, FsmFaultCode.ILLEGAL_STAGE_TRANSITION)
        self.assertEqual(events[2].fault_code, FsmFaultCode.EXCESSIVE_NESTING_DEPTH)
        self.assertEqual(events[2].skipped_tokens, 1)
        self.assertEqual(fsm.current_stage, PipelineStage.ALIGN)

    def test_orphan_content_before_initial_step_marker_faults(self) -> None:
        _, events = _run_fsm("orphan_key: 123\n---step: hdr\nstage: header\n")
        self.assertIsInstance(events[0], StepFaultEvent)
        assert isinstance(events[0], StepFaultEvent)
        self.assertEqual(events[0].fault_code, FsmFaultCode.ORPHAN_CONTENT_BEFORE_STEP)
        self.assertIsInstance(events[1], PipelineStepFrame)

    def test_truncated_eof_frame_and_hanging_mapping_detected(self) -> None:
        _, ev1 = _run_fsm("---step: hdr\nstage: header\nparams:\n")
        self.assertIsInstance(ev1[0], StepFaultEvent)
        assert isinstance(ev1[0], StepFaultEvent)
        self.assertEqual(ev1[0].fault_code, FsmFaultCode.TRUNCATED_EOF_FRAME)

        _, ev2 = _run_fsm("---step: hdr\nstage: header\n", eof_truncated_utf8=True)
        self.assertIsInstance(ev2[0], StepFaultEvent)
        assert isinstance(ev2[0], StepFaultEvent)
        self.assertEqual(ev2[0].fault_code, FsmFaultCode.TRUNCATED_EOF_FRAME)

        _, ev3 = _run_fsm("---step: hdr\nstage: header\n---step: cut_align\nstage: align\n")
        self.assertIsInstance(ev3[1], StepFaultEvent)
        assert isinstance(ev3[1], StepFaultEvent)
        self.assertEqual(ev3[1].fault_code, FsmFaultCode.TRUNCATED_EOF_FRAME)

    def test_lex_fault_mid_step_resynchronizes_on_next_step_marker(self) -> None:
        script = (
            "---step: broken\n"
            "stage: header\n"
            'note: "unclosed\n'
            "extra_skipped: 1\n"
            "---step: recovered\n"
            "stage: qc\n"
            "sample_id: S2\n"
        )
        fsm, events = _run_fsm(script)
        self.assertEqual(len(events), 2)
        self.assertIsInstance(events[0], StepFaultEvent)
        assert isinstance(events[0], StepFaultEvent)
        self.assertEqual(events[0].fault_code, FsmFaultCode.LEX_SYNTAX_FAULT)
        self.assertEqual(events[0].skipped_tokens, 1)
        self.assertIsInstance(events[1], PipelineStepFrame)
        self.assertEqual(fsm.current_stage, PipelineStage.QC)

    def test_missing_or_reserved_stage_does_not_corrupt_current_stage(self) -> None:
        script = (
            "---step: hdr\nstage: header\n"
            "---step: no_stage\nsample_id: X\n"
            "---step: bad_init\nstage: init\n"
            "---step: ok_align\nstage: align\nsample_id: X\n"
        )
        fsm, events = _run_fsm(script)
        self.assertEqual(events[1].fault_code, FsmFaultCode.MISSING_OR_INVALID_STAGE)
        self.assertEqual(events[2].fault_code, FsmFaultCode.MISSING_OR_INVALID_STAGE)
        self.assertIsInstance(events[3], PipelineStepFrame)
        self.assertEqual(fsm.current_stage, PipelineStage.ALIGN)

    def test_step_token_budget_exceeded_isolated_cleanly(self) -> None:
        lines = ["---step: giant", "stage: header"] + [f"k{i}: {i}" for i in range(12)]
        lines.extend(["---step: small_qc", "stage: qc", "sample_id: OK"])
        _, events = _run_fsm("\n".join(lines) + "\n", config=FsmConfig(max_tokens_per_step=5))
        self.assertIsInstance(events[0], StepFaultEvent)
        assert isinstance(events[0], StepFaultEvent)
        self.assertEqual(events[0].fault_code, FsmFaultCode.STEP_BUDGET_EXCEEDED)
        self.assertIsInstance(events[1], PipelineStepFrame)


if __name__ == "__main__":
    unittest.main()
