from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class PipelineStage(str, Enum):
    INIT = "init"
    HEADER = "header"
    QC = "qc"
    TRIM = "trim"
    ALIGN = "align"
    VARIANT_CALL = "variant_call"
    ANNOTATION = "annotation"
    DISPATCH = "dispatch"


class FsmFaultCode(str, Enum):
    ORPHAN_CONTENT_BEFORE_STEP = "ORPHAN_CONTENT_BEFORE_STEP"
    MISSING_OR_INVALID_STAGE = "MISSING_OR_INVALID_STAGE"
    ILLEGAL_STAGE_TRANSITION = "ILLEGAL_STAGE_TRANSITION"
    EXCESSIVE_NESTING_DEPTH = "EXCESSIVE_NESTING_DEPTH"
    MALFORMED_INDENTATION = "MALFORMED_INDENTATION"
    LEX_SYNTAX_FAULT = "LEX_SYNTAX_FAULT"
    TRUNCATED_EOF_FRAME = "TRUNCATED_EOF_FRAME"
    STEP_BUDGET_EXCEEDED = "STEP_BUDGET_EXCEEDED"


@dataclass(frozen=True, slots=True)
class ToolInvocation:
    tool_name: str
    arguments: dict[str, Any]
    line_no: int
    byte_offset: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "tool_name": self.tool_name,
            "arguments": dict(self.arguments),
            "line_no": self.line_no,
            "byte_offset": self.byte_offset,
        }


@dataclass(frozen=True, slots=True)
class PipelineStepFrame:
    step_seq: int
    step_name: str
    stage: PipelineStage
    start_byte_offset: int
    start_line_no: int
    fields: dict[str, Any]
    tool_calls: tuple[ToolInvocation, ...]
    payload_digest: str
    max_depth_seen: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "step_seq": self.step_seq,
            "step_name": self.step_name,
            "stage": self.stage.value,
            "start_byte_offset": self.start_byte_offset,
            "start_line_no": self.start_line_no,
            "fields": dict(self.fields),
            "tool_calls": [tc.to_dict() for tc in self.tool_calls],
            "payload_digest": self.payload_digest,
            "max_depth_seen": self.max_depth_seen,
        }


@dataclass(frozen=True, slots=True)
class StepFaultEvent:
    step_seq: int
    step_name: str
    fault_code: FsmFaultCode
    detail: str
    byte_offset: int
    line_no: int
    raw_excerpt: str = ""
    skipped_tokens: int = 0
    extra: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "step_seq": self.step_seq,
            "step_name": self.step_name,
            "fault_code": self.fault_code.value,
            "detail": self.detail,
            "byte_offset": self.byte_offset,
            "line_no": self.line_no,
            "raw_excerpt": self.raw_excerpt,
            "skipped_tokens": self.skipped_tokens,
            "extra": dict(self.extra),
        }


@dataclass(frozen=True, slots=True)
class FsmConfig:
    max_nesting_depth: int = 8
    max_tokens_per_step: int = 512
