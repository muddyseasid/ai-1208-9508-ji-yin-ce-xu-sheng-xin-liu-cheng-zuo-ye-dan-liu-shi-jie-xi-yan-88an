from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class LexTokenKind(str, Enum):
    STEP_MARKER = "STEP_MARKER"
    MAPPING_OPEN = "MAPPING_OPEN"
    KEY_VALUE = "KEY_VALUE"
    LIST_ITEM = "LIST_ITEM"
    TOOL_CALL = "TOOL_CALL"
    LEX_FAULT = "LEX_FAULT"


class LexFaultCode(str, Enum):
    TAB_INDENT = "TAB_INDENT"
    EMPTY_STEP_NAME = "EMPTY_STEP_NAME"
    MISSING_COLON = "MISSING_COLON"
    UNCLOSED_QUOTE = "UNCLOSED_QUOTE"
    INVALID_ESCAPE = "INVALID_ESCAPE"
    UNCLOSED_TOOL_CALL = "UNCLOSED_TOOL_CALL"
    INVALID_TOOL_SYNTAX = "INVALID_TOOL_SYNTAX"
    TOO_MANY_TOOL_ARGS = "TOO_MANY_TOOL_ARGS"
    LINE_TOO_LONG = "LINE_TOO_LONG"


@dataclass(frozen=True, slots=True)
class LexerLimits:
    max_line_chars: int = 8192
    max_tool_args: int = 32
    max_tool_chars: int = 16384


@dataclass(frozen=True, slots=True)
class LexToken:
    kind: LexTokenKind
    indent: int
    line_no: int
    byte_offset: int
    key: str = ""
    value: Any = None
    raw_text: str = ""
    fault_code: LexFaultCode | None = None
    detail: str = ""
    tool_args: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "kind": self.kind.value,
            "indent": self.indent,
            "line_no": self.line_no,
            "byte_offset": self.byte_offset,
            "key": self.key,
            "value": self.value,
        }
        if self.tool_args:
            payload["tool_args"] = dict(self.tool_args)
        if self.fault_code is not None:
            payload["fault_code"] = self.fault_code.value
            payload["detail"] = self.detail
        return payload
