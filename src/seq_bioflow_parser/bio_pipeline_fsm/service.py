from __future__ import annotations

import hashlib
import json
from typing import Any

from seq_bioflow_parser.bio_pipeline_fsm.contracts import (
    FsmConfig,
    FsmFaultCode,
    PipelineStage,
    PipelineStepFrame,
    StepFaultEvent,
    ToolInvocation,
)
from seq_bioflow_parser.indent_tag_lexer.contracts import LexToken, LexTokenKind

ALLOWED_STAGE_TRANSITIONS: dict[PipelineStage, frozenset[PipelineStage]] = {
    PipelineStage.INIT: frozenset({PipelineStage.HEADER, PipelineStage.QC}),
    PipelineStage.HEADER: frozenset(
        {PipelineStage.HEADER, PipelineStage.QC, PipelineStage.TRIM, PipelineStage.ALIGN}
    ),
    PipelineStage.QC: frozenset({PipelineStage.QC, PipelineStage.TRIM, PipelineStage.ALIGN}),
    PipelineStage.TRIM: frozenset({PipelineStage.TRIM, PipelineStage.QC, PipelineStage.ALIGN}),
    PipelineStage.ALIGN: frozenset(
        {
            PipelineStage.ALIGN,
            PipelineStage.QC,
            PipelineStage.TRIM,
            PipelineStage.VARIANT_CALL,
            PipelineStage.DISPATCH,
        }
    ),
    PipelineStage.VARIANT_CALL: frozenset(
        {
            PipelineStage.VARIANT_CALL,
            PipelineStage.QC,
            PipelineStage.ALIGN,
            PipelineStage.ANNOTATION,
            PipelineStage.DISPATCH,
        }
    ),
    PipelineStage.ANNOTATION: frozenset(
        {
            PipelineStage.ANNOTATION,
            PipelineStage.QC,
            PipelineStage.ALIGN,
            PipelineStage.VARIANT_CALL,
            PipelineStage.DISPATCH,
        }
    ),
    PipelineStage.DISPATCH: frozenset(
        {PipelineStage.DISPATCH, PipelineStage.QC, PipelineStage.HEADER}
    ),
}

EXECUTION_STAGES_REQUIRING_SAMPLE: frozenset[PipelineStage] = frozenset(
    {
        PipelineStage.TRIM,
        PipelineStage.ALIGN,
        PipelineStage.VARIANT_CALL,
        PipelineStage.ANNOTATION,
        PipelineStage.DISPATCH,
    }
)


class _FrameBuilder:
    def __init__(self, step_seq: int, step_name: str, start_byte: int, start_line: int) -> None:
        self.step_seq = step_seq
        self.step_name = step_name
        self.start_byte = start_byte
        self.start_line = start_line
        self.fields: dict[str, Any] = {}
        self.tool_calls: list[ToolInvocation] = []
        # Each scope frame: (owner_indent, key_in_parent, parent_dict, container)
        self.scope_stack: list[tuple[int, str, dict[str, Any], Any]] = []
        self.max_depth_seen = 0
        self.token_count = 0
        self.last_was_mapping_open = False
        self.fault: StepFaultEvent | None = None
        self.skipped_tokens = 0


class BioPipelineStateMachine:
    """Finite state machine assembling bioinformatics step frames with stage & depth guards."""

    def __init__(self, config: FsmConfig | None = None) -> None:
        self._config = config or FsmConfig()
        self._stage = PipelineStage.INIT
        self._step_seq = 0
        self._active: _FrameBuilder | None = None
        self._frames_emitted = 0
        self._faults_emitted = 0

    @property
    def current_stage(self) -> PipelineStage:
        return self._stage

    @property
    def frames_emitted(self) -> int:
        return self._frames_emitted

    @property
    def faults_emitted(self) -> int:
        return self._faults_emitted

    def feed_tokens(
        self, tokens: list[LexToken]
    ) -> list[PipelineStepFrame | StepFaultEvent]:
        events: list[PipelineStepFrame | StepFaultEvent] = []
        for tok in tokens:
            self._handle_token(tok, events)
        return events

    def finish(self, eof_truncated_utf8: bool = False) -> list[PipelineStepFrame | StepFaultEvent]:
        events: list[PipelineStepFrame | StepFaultEvent] = []
        if self._active is not None:
            self._finalize_active(events, at_eof=True, eof_truncated_utf8=eof_truncated_utf8)
        return events

    def _handle_token(
        self, tok: LexToken, events: list[PipelineStepFrame | StepFaultEvent]
    ) -> None:
        if tok.kind == LexTokenKind.STEP_MARKER:
            if self._active is not None:
                self._finalize_active(events, at_eof=False, eof_truncated_utf8=False)
            self._step_seq += 1
            self._active = _FrameBuilder(
                step_seq=self._step_seq,
                step_name=str(tok.value),
                start_byte=tok.byte_offset,
                start_line=tok.line_no,
            )
            return

        if self._active is None:
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=self._step_seq,
                    step_name="<orphan>",
                    fault_code=FsmFaultCode.ORPHAN_CONTENT_BEFORE_STEP,
                    detail="Received content before initial ---step: header",
                    byte_offset=tok.byte_offset,
                    line_no=tok.line_no,
                    raw_excerpt=tok.raw_text[:160],
                )
            )
            return

        builder = self._active
        if builder.fault is not None:
            builder.skipped_tokens += 1
            return

        builder.token_count += 1
        if builder.token_count > self._config.max_tokens_per_step:
            self._trip_fault(
                builder,
                FsmFaultCode.STEP_BUDGET_EXCEEDED,
                f"Step exceeded {self._config.max_tokens_per_step} token budget",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return

        if tok.kind == LexTokenKind.LEX_FAULT:
            self._trip_fault(
                builder,
                FsmFaultCode.LEX_SYNTAX_FAULT,
                f"{tok.fault_code.value if tok.fault_code else 'LEX_FAULT'}: {tok.detail}",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
                extra={"lex_fault_code": tok.fault_code.value if tok.fault_code else "UNKNOWN"},
            )
            return

        if tok.kind == LexTokenKind.TOOL_CALL:
            builder.last_was_mapping_open = False
            builder.tool_calls.append(
                ToolInvocation(
                    tool_name=tok.key,
                    arguments=dict(tok.tool_args),
                    line_no=tok.line_no,
                    byte_offset=tok.byte_offset,
                )
            )
            return

        if tok.kind == LexTokenKind.MAPPING_OPEN:
            self._apply_mapping_open(builder, tok)
            return
        if tok.kind == LexTokenKind.KEY_VALUE:
            self._apply_key_value(builder, tok)
            return
        if tok.kind == LexTokenKind.LIST_ITEM:
            self._apply_list_item(builder, tok)

    def _unwind_scopes(self, builder: _FrameBuilder, indent: int) -> None:
        while builder.scope_stack and builder.scope_stack[-1][0] >= indent:
            builder.scope_stack.pop()

    def _apply_mapping_open(self, builder: _FrameBuilder, tok: LexToken) -> None:
        self._unwind_scopes(builder, tok.indent)
        if tok.indent > 0 and not builder.scope_stack:
            self._trip_fault(
                builder,
                FsmFaultCode.MALFORMED_INDENTATION,
                f"Indented mapping '{tok.key}' at col {tok.indent} has no enclosing parent block",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return
        parent = builder.fields if not builder.scope_stack else builder.scope_stack[-1][3]
        if not isinstance(parent, dict):
            self._trip_fault(
                builder,
                FsmFaultCode.MALFORMED_INDENTATION,
                f"Cannot open nested mapping '{tok.key}' inside a list block",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return
        new_depth = len(builder.scope_stack) + 1
        if new_depth > self._config.max_nesting_depth:
            self._trip_fault(
                builder,
                FsmFaultCode.EXCESSIVE_NESTING_DEPTH,
                f"Nesting depth {new_depth} exceeds max_nesting_depth={self._config.max_nesting_depth}",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return
        child: dict[str, Any] = {}
        parent[tok.key] = child
        builder.scope_stack.append((tok.indent, tok.key, parent, child))
        builder.max_depth_seen = max(builder.max_depth_seen, new_depth)
        builder.last_was_mapping_open = True

    def _apply_key_value(self, builder: _FrameBuilder, tok: LexToken) -> None:
        self._unwind_scopes(builder, tok.indent)
        if tok.indent > 0 and not builder.scope_stack:
            self._trip_fault(
                builder,
                FsmFaultCode.MALFORMED_INDENTATION,
                f"Indented field '{tok.key}' at col {tok.indent} lacks parent section",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return
        parent = builder.fields if not builder.scope_stack else builder.scope_stack[-1][3]
        if not isinstance(parent, dict):
            self._trip_fault(
                builder,
                FsmFaultCode.MALFORMED_INDENTATION,
                f"Key '{tok.key}' cannot appear inside list block",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return
        parent[tok.key] = tok.value
        builder.last_was_mapping_open = False

    def _apply_list_item(self, builder: _FrameBuilder, tok: LexToken) -> None:
        self._unwind_scopes(builder, tok.indent)
        if not builder.scope_stack:
            self._trip_fault(
                builder,
                FsmFaultCode.MALFORMED_INDENTATION,
                "List item has no enclosing mapping key",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return
        owner_indent, key_in_parent, parent_dict, container = builder.scope_stack[-1]
        if isinstance(container, dict) and not container:
            new_list: list[Any] = [tok.value]
            parent_dict[key_in_parent] = new_list
            builder.scope_stack[-1] = (owner_indent, key_in_parent, parent_dict, new_list)
        elif isinstance(container, list):
            container.append(tok.value)
        else:
            self._trip_fault(
                builder,
                FsmFaultCode.MALFORMED_INDENTATION,
                f"Cannot mix list item into populated mapping '{key_in_parent}'",
                tok.byte_offset,
                tok.line_no,
                tok.raw_text,
            )
            return
        builder.last_was_mapping_open = False

    def _trip_fault(
        self,
        builder: _FrameBuilder,
        code: FsmFaultCode,
        detail: str,
        byte_offset: int,
        line_no: int,
        raw_text: str,
        extra: dict[str, Any] | None = None,
    ) -> None:
        builder.fault = StepFaultEvent(
            step_seq=builder.step_seq,
            step_name=builder.step_name,
            fault_code=code,
            detail=detail,
            byte_offset=byte_offset,
            line_no=line_no,
            raw_excerpt=raw_text[:180],
            extra=extra or {},
        )

    def _finalize_active(
        self,
        events: list[PipelineStepFrame | StepFaultEvent],
        at_eof: bool,
        eof_truncated_utf8: bool,
    ) -> None:
        builder = self._active
        self._active = None
        if builder is None:
            return

        if builder.fault is not None:
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=builder.fault.step_seq,
                    step_name=builder.fault.step_name,
                    fault_code=builder.fault.fault_code,
                    detail=builder.fault.detail,
                    byte_offset=builder.fault.byte_offset,
                    line_no=builder.fault.line_no,
                    raw_excerpt=builder.fault.raw_excerpt,
                    skipped_tokens=builder.skipped_tokens,
                    extra=dict(builder.fault.extra),
                )
            )
            return

        if at_eof and (eof_truncated_utf8 or builder.last_was_mapping_open or not builder.fields):
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=builder.step_seq,
                    step_name=builder.step_name,
                    fault_code=FsmFaultCode.TRUNCATED_EOF_FRAME,
                    detail="Step frame truncated at EOF before completion",
                    byte_offset=builder.start_byte,
                    line_no=builder.start_line,
                    raw_excerpt=json.dumps(builder.fields, ensure_ascii=False)[:180],
                )
            )
            return

        raw_stage = builder.fields.get("stage")
        if not isinstance(raw_stage, str):
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=builder.step_seq,
                    step_name=builder.step_name,
                    fault_code=FsmFaultCode.MISSING_OR_INVALID_STAGE,
                    detail="Step missing string 'stage' field",
                    byte_offset=builder.start_byte,
                    line_no=builder.start_line,
                )
            )
            return

        try:
            target_stage = PipelineStage(raw_stage.strip().lower())
        except ValueError:
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=builder.step_seq,
                    step_name=builder.step_name,
                    fault_code=FsmFaultCode.MISSING_OR_INVALID_STAGE,
                    detail=f"Unknown pipeline stage: {raw_stage}",
                    byte_offset=builder.start_byte,
                    line_no=builder.start_line,
                )
            )
            return

        if target_stage == PipelineStage.INIT:
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=builder.step_seq,
                    step_name=builder.step_name,
                    fault_code=FsmFaultCode.MISSING_OR_INVALID_STAGE,
                    detail="Reserved stage 'init' cannot appear in runsheet",
                    byte_offset=builder.start_byte,
                    line_no=builder.start_line,
                )
            )
            return

        if at_eof and target_stage in EXECUTION_STAGES_REQUIRING_SAMPLE and "sample_id" not in builder.fields:
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=builder.step_seq,
                    step_name=builder.step_name,
                    fault_code=FsmFaultCode.TRUNCATED_EOF_FRAME,
                    detail=f"Execution stage '{target_stage.value}' truncated before sample_id",
                    byte_offset=builder.start_byte,
                    line_no=builder.start_line,
                )
            )
            return

        allowed = ALLOWED_STAGE_TRANSITIONS.get(self._stage, frozenset())
        if target_stage not in allowed:
            self._faults_emitted += 1
            events.append(
                StepFaultEvent(
                    step_seq=builder.step_seq,
                    step_name=builder.step_name,
                    fault_code=FsmFaultCode.ILLEGAL_STAGE_TRANSITION,
                    detail=f"Illegal stage transition: {self._stage.value} -> {target_stage.value}",
                    byte_offset=builder.start_byte,
                    line_no=builder.start_line,
                    extra={"from_stage": self._stage.value, "to_stage": target_stage.value},
                )
            )
            return

        self._stage = target_stage
        self._frames_emitted += 1
        canonical = json.dumps(
            {
                "step_name": builder.step_name,
                "stage": target_stage.value,
                "fields": builder.fields,
                "tool_calls": [
                    {"tool_name": tc.tool_name, "arguments": tc.arguments}
                    for tc in builder.tool_calls
                ],
            },
            sort_keys=True,
            ensure_ascii=False,
        )
        digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
        events.append(
            PipelineStepFrame(
                step_seq=builder.step_seq,
                step_name=builder.step_name,
                stage=target_stage,
                start_byte_offset=builder.start_byte,
                start_line_no=builder.start_line,
                fields=dict(builder.fields),
                tool_calls=tuple(builder.tool_calls),
                payload_digest=digest,
                max_depth_seen=builder.max_depth_seen,
            )
        )
