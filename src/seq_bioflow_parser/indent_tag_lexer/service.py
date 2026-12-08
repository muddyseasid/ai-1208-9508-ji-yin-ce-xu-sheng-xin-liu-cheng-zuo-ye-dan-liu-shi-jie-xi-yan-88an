from __future__ import annotations

import re
from typing import Any

from seq_bioflow_parser.indent_tag_lexer.contracts import (
    LexerLimits,
    LexFaultCode,
    LexToken,
    LexTokenKind,
)
from seq_bioflow_parser.utf8_barcode_decoder.contracts import DecodedCharSpan

_INT_UNDERSCORE_RE = re.compile(r"^[+-]?\d+(?:_\d+)*$")
_INT_COMMA_RE = re.compile(r"^[+-]?\d{1,3}(?:,\d{3})+$")
_FLOAT_RE = re.compile(r"^[+-]?(?:\d+(?:_\d+)*\.\d*(?:_\d+)*|\.\d+(?:_\d+)*)(?:[eE][+-]?\d+)?$")
_SCI_INT_RE = re.compile(r"^[+-]?\d+[eE][+-]?\d+$")
_TOOL_NAME_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_ARG_KEY_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_STEP_PREFIX = "---step:"


class _ScalarParseError(Exception):
    def __init__(self, code: LexFaultCode, detail: str) -> None:
        self.code = code
        self.detail = detail
        super().__init__(detail)


def _strip_unquoted_comment(text: str) -> str:
    quote: str | None = None
    escaped = False
    for idx, ch in enumerate(text):
        if quote is not None:
            if escaped:
                escaped = False
            elif ch == "\\" and quote == '"':
                escaped = True
            elif ch == quote:
                quote = None
            continue
        if ch in ('"', "'"):
            quote = ch
        elif ch == "#":
            if idx == 0 or text[idx - 1].isspace():
                return text[:idx].rstrip()
    return text.rstrip()


def _unescape_double_quoted(body: str) -> str:
    out: list[str] = []
    idx = 0
    length = len(body)
    while idx < length:
        ch = body[idx]
        if ch != "\\":
            out.append(ch)
            idx += 1
            continue
        if idx + 1 >= length:
            raise _ScalarParseError(LexFaultCode.INVALID_ESCAPE, "Dangling backslash at end of string")
        nxt = body[idx + 1]
        if nxt == '"':
            out.append('"')
            idx += 2
        elif nxt == "\\":
            out.append("\\")
            idx += 2
        elif nxt == "n":
            out.append("\n")
            idx += 2
        elif nxt == "r":
            out.append("\r")
            idx += 2
        elif nxt == "t":
            out.append("\t")
            idx += 2
        elif nxt == "u":
            hex_part = body[idx + 2 : idx + 6]
            if len(hex_part) != 4 or any(c not in "0123456789abcdefABCDEF" for c in hex_part):
                raise _ScalarParseError(
                    LexFaultCode.INVALID_ESCAPE, f"Invalid \\u escape sequence: \\u{hex_part}"
                )
            codepoint = int(hex_part, 16)
            if 0xD800 <= codepoint <= 0xDFFF:
                raise _ScalarParseError(
                    LexFaultCode.INVALID_ESCAPE, f"Surrogate escape \\u{hex_part} forbidden"
                )
            out.append(chr(codepoint))
            idx += 6
        else:
            raise _ScalarParseError(LexFaultCode.INVALID_ESCAPE, f"Unknown escape sequence \\{nxt}")
    return "".join(out)


def _parse_scalar(raw: str) -> Any:
    cleaned = _strip_unquoted_comment(raw.strip())
    if not cleaned:
        return ""
    if cleaned[0] == '"':
        if len(cleaned) < 2 or cleaned[-1] != '"':
            raise _ScalarParseError(LexFaultCode.UNCLOSED_QUOTE, "Unclosed double-quoted literal")
        inner = cleaned[1:-1]
        # Verify the final quote is not escaped.
        backslashes = 0
        pos = len(inner) - 1
        while pos >= 0 and inner[pos] == "\\":
            backslashes += 1
            pos -= 1
        if backslashes % 2 == 1:
            raise _ScalarParseError(LexFaultCode.UNCLOSED_QUOTE, "Escaped closing quote leaves string open")
        return _unescape_double_quoted(inner)
    if cleaned[0] == "'":
        if len(cleaned) < 2 or cleaned[-1] != "'":
            raise _ScalarParseError(LexFaultCode.UNCLOSED_QUOTE, "Unclosed single-quoted literal")
        return cleaned[1:-1].replace("''", "'")

    lower = cleaned.lower()
    if lower == "true":
        return True
    if lower == "false":
        return False
    if lower in ("null", "~"):
        return None
    if _INT_UNDERSCORE_RE.match(cleaned):
        return int(cleaned.replace("_", ""))
    if _INT_COMMA_RE.match(cleaned):
        return int(cleaned.replace(",", ""))
    if _FLOAT_RE.match(cleaned) or _SCI_INT_RE.match(cleaned):
        return float(cleaned.replace("_", ""))
    return cleaned


def _split_tool_arguments(arg_body: str) -> list[str]:
    parts: list[str] = []
    cur: list[str] = []
    quote: str | None = None
    escaped = False
    depth = 0
    for ch in arg_body:
        if quote is not None:
            cur.append(ch)
            if escaped:
                escaped = False
            elif ch == "\\" and quote == '"':
                escaped = True
            elif ch == quote:
                quote = None
            continue
        if ch in ('"', "'"):
            quote = ch
            cur.append(ch)
        elif ch in ("(", "["):
            depth += 1
            cur.append(ch)
        elif ch in (")", "]"):
            depth = max(0, depth - 1)
            cur.append(ch)
        elif ch == "," and depth == 0:
            segment = "".join(cur).strip()
            if segment:
                parts.append(segment)
            cur.clear()
        else:
            cur.append(ch)
    if quote is not None:
        raise _ScalarParseError(LexFaultCode.UNCLOSED_QUOTE, "Unclosed quote inside @tool call")
    tail = "".join(cur).strip()
    if tail:
        parts.append(tail)
    return parts


class IndentTagLexer:
    """Character-incremental lexer for YAML-like runsheet sections and @tool(...) tags."""

    def __init__(self, limits: LexerLimits | None = None) -> None:
        self._limits = limits or LexerLimits()
        self._line_chars: list[str] = []
        self._line_start_byte: int | None = None
        self._line_no = 1
        self._pending_cr = False
        self._line_overflow = False

        self._tool_active = False
        self._tool_chars: list[str] = []
        self._tool_start_byte = 0
        self._tool_start_line = 1
        self._tool_indent = 0
        self._tool_paren_depth = 0
        self._tool_quote: str | None = None
        self._tool_escape = False

    @property
    def has_pending_state(self) -> bool:
        return bool(self._line_chars) or self._tool_active or self._pending_cr

    def feed_span(self, span: DecodedCharSpan) -> list[LexToken]:
        tokens: list[LexToken] = []
        for idx, ch in enumerate(span.text):
            byte_off = span.byte_offset_for(idx)
            self._consume_char(ch, byte_off, tokens)
        return tokens

    def feed_text(self, text: str, start_byte_offset: int = 0) -> list[LexToken]:
        tokens: list[LexToken] = []
        byte_off = start_byte_offset
        for ch in text:
            self._consume_char(ch, byte_off, tokens)
            byte_off += len(ch.encode("utf-8"))
        return tokens

    def flush(self) -> list[LexToken]:
        tokens: list[LexToken] = []
        if self._pending_cr:
            self._pending_cr = False
            self._finalize_line(tokens)
        elif self._line_chars:
            self._finalize_line(tokens)
        if self._tool_active:
            raw_tool = "".join(self._tool_chars).strip()
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=self._tool_indent,
                    line_no=self._tool_start_line,
                    byte_offset=self._tool_start_byte,
                    raw_text=raw_tool[:240],
                    fault_code=LexFaultCode.UNCLOSED_TOOL_CALL,
                    detail="Unclosed @tool(...) invocation at EOF",
                )
            )
            self._reset_tool_state()
        return tokens

    def _consume_char(self, ch: str, byte_offset: int, tokens: list[LexToken]) -> None:
        if self._pending_cr:
            self._pending_cr = False
            self._finalize_line(tokens)
            if ch == "\n":
                return

        if ch == "\r":
            self._pending_cr = True
            return
        if ch == "\n":
            self._finalize_line(tokens)
            return

        if self._line_start_byte is None:
            self._line_start_byte = byte_offset
        if len(self._line_chars) < self._limits.max_line_chars:
            self._line_chars.append(ch)
        else:
            self._line_overflow = True

    def _finalize_line(self, tokens: list[LexToken]) -> None:
        line_no = self._line_no
        self._line_no += 1
        start_byte = 0 if self._line_start_byte is None else self._line_start_byte
        raw_line = "".join(self._line_chars)
        overflow = self._line_overflow
        self._line_chars.clear()
        self._line_start_byte = None
        self._line_overflow = False

        if overflow:
            if self._tool_active:
                self._abort_tool_call(tokens, "Unclosed @tool(...) interrupted by oversized line")
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=0,
                    line_no=line_no,
                    byte_offset=start_byte,
                    raw_text=raw_line[:200],
                    fault_code=LexFaultCode.LINE_TOO_LONG,
                    detail=f"Line exceeds limit of {self._limits.max_line_chars} chars",
                )
            )
            return

        if self._tool_active:
            if raw_line.startswith(_STEP_PREFIX):
                self._abort_tool_call(tokens, "Unclosed @tool(...) interrupted by next ---step: marker")
            else:
                self._append_tool_fragment(raw_line, line_no, start_byte, tokens)
                return

        if not raw_line.strip():
            return

        indent = 0
        for ch in raw_line:
            if ch == " ":
                indent += 1
            elif ch == "\t":
                tokens.append(
                    LexToken(
                        kind=LexTokenKind.LEX_FAULT,
                        indent=indent,
                        line_no=line_no,
                        byte_offset=start_byte,
                        raw_text=raw_line[:200],
                        fault_code=LexFaultCode.TAB_INDENT,
                        detail="Tab character forbidden in indentation",
                    )
                )
                return
            else:
                break

        content = raw_line[indent:]
        if content.startswith("#"):
            return

        if indent == 0 and content.startswith(_STEP_PREFIX):
            step_name = _strip_unquoted_comment(content[len(_STEP_PREFIX) :]).strip()
            if not step_name:
                tokens.append(
                    LexToken(
                        kind=LexTokenKind.LEX_FAULT,
                        indent=0,
                        line_no=line_no,
                        byte_offset=start_byte,
                        raw_text=raw_line,
                        fault_code=LexFaultCode.EMPTY_STEP_NAME,
                        detail="Step header missing step name after ---step:",
                    )
                )
                return
            tokens.append(
                LexToken(
                    kind=LexTokenKind.STEP_MARKER,
                    indent=0,
                    line_no=line_no,
                    byte_offset=start_byte,
                    key="step",
                    value=step_name,
                    raw_text=raw_line,
                )
            )
            return

        if content.startswith("@"):
            self._tool_active = True
            self._tool_chars.clear()
            self._tool_start_byte = start_byte
            self._tool_start_line = line_no
            self._tool_indent = indent
            self._tool_paren_depth = 0
            self._tool_quote = None
            self._tool_escape = False
            self._append_tool_fragment(content, line_no, start_byte, tokens)
            return

        if content.startswith("- ") or content == "-":
            item_raw = content[1:].strip()
            try:
                val = _parse_scalar(item_raw)
            except _ScalarParseError as exc:
                tokens.append(
                    LexToken(
                        kind=LexTokenKind.LEX_FAULT,
                        indent=indent,
                        line_no=line_no,
                        byte_offset=start_byte,
                        raw_text=raw_line[:200],
                        fault_code=exc.code,
                        detail=exc.detail,
                    )
                )
                return
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LIST_ITEM,
                    indent=indent,
                    line_no=line_no,
                    byte_offset=start_byte,
                    value=val,
                    raw_text=raw_line,
                )
            )
            return

        colon_idx = self._find_key_colon(content)
        if colon_idx < 0:
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=indent,
                    line_no=line_no,
                    byte_offset=start_byte,
                    raw_text=raw_line[:200],
                    fault_code=LexFaultCode.MISSING_COLON,
                    detail="Expected 'key: value' mapping entry",
                )
            )
            return

        key = content[:colon_idx].strip()
        rest = content[colon_idx + 1 :].strip()
        if not key:
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=indent,
                    line_no=line_no,
                    byte_offset=start_byte,
                    raw_text=raw_line[:200],
                    fault_code=LexFaultCode.MISSING_COLON,
                    detail="Empty mapping key before colon",
                )
            )
            return

        cleaned_rest = _strip_unquoted_comment(rest)
        if not cleaned_rest:
            tokens.append(
                LexToken(
                    kind=LexTokenKind.MAPPING_OPEN,
                    indent=indent,
                    line_no=line_no,
                    byte_offset=start_byte,
                    key=key,
                    raw_text=raw_line,
                )
            )
            return

        try:
            parsed_val = _parse_scalar(rest)
        except _ScalarParseError as exc:
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=indent,
                    line_no=line_no,
                    byte_offset=start_byte,
                    key=key,
                    raw_text=raw_line[:200],
                    fault_code=exc.code,
                    detail=exc.detail,
                )
            )
            return

        tokens.append(
            LexToken(
                kind=LexTokenKind.KEY_VALUE,
                indent=indent,
                line_no=line_no,
                byte_offset=start_byte,
                key=key,
                value=parsed_val,
                raw_text=raw_line,
            )
        )

    @staticmethod
    def _find_key_colon(content: str) -> int:
        quote: str | None = None
        for idx, ch in enumerate(content):
            if quote is not None:
                if ch == quote:
                    quote = None
                continue
            if ch in ('"', "'"):
                quote = ch
            elif ch == ":":
                return idx
        return -1

    def _append_tool_fragment(
        self, fragment: str, line_no: int, start_byte: int, tokens: list[LexToken]
    ) -> None:
        if self._tool_chars:
            self._tool_chars.append(" ")
        self._tool_chars.append(fragment.strip())
        if sum(len(part) for part in self._tool_chars) > self._limits.max_tool_chars:
            self._abort_tool_call(tokens, "@tool(...) call exceeded max character budget")
            return

        seen_open_paren = self._tool_paren_depth > 0 or "(" in "".join(self._tool_chars)
        for ch in fragment:
            if self._tool_quote is not None:
                if self._tool_escape:
                    self._tool_escape = False
                elif ch == "\\" and self._tool_quote == '"':
                    self._tool_escape = True
                elif ch == self._tool_quote:
                    self._tool_quote = None
                continue
            if ch in ('"', "'"):
                self._tool_quote = ch
            elif ch == "(":
                self._tool_paren_depth += 1
                seen_open_paren = True
            elif ch == ")":
                self._tool_paren_depth -= 1

        if not seen_open_paren:
            self._abort_tool_call(
                tokens, "Invalid @tool call missing '('", LexFaultCode.INVALID_TOOL_SYNTAX
            )
            return
        if self._tool_paren_depth < 0:
            self._abort_tool_call(
                tokens, "Unmatched ')' in @tool call", LexFaultCode.INVALID_TOOL_SYNTAX
            )
            return
        if self._tool_paren_depth == 0 and self._tool_quote is None:
            raw_tool = "".join(self._tool_chars).strip()
            self._emit_parsed_tool(raw_tool, tokens)
            self._reset_tool_state()

    def _emit_parsed_tool(self, raw_tool: str, tokens: list[LexToken]) -> None:
        open_idx = raw_tool.find("(")
        close_idx = raw_tool.rfind(")")
        if open_idx <= 1 or close_idx <= open_idx:
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=self._tool_indent,
                    line_no=self._tool_start_line,
                    byte_offset=self._tool_start_byte,
                    raw_text=raw_tool[:200],
                    fault_code=LexFaultCode.INVALID_TOOL_SYNTAX,
                    detail="Malformed @tool(...) envelope",
                )
            )
            return
        tool_name = raw_tool[1:open_idx].strip()
        trailing = _strip_unquoted_comment(raw_tool[close_idx + 1 :]).strip()
        if not _TOOL_NAME_RE.match(tool_name) or trailing:
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=self._tool_indent,
                    line_no=self._tool_start_line,
                    byte_offset=self._tool_start_byte,
                    raw_text=raw_tool[:200],
                    fault_code=LexFaultCode.INVALID_TOOL_SYNTAX,
                    detail=f"Invalid tool name or trailing garbage: {tool_name}",
                )
            )
            return

        arg_body = raw_tool[open_idx + 1 : close_idx].strip()
        args: dict[str, Any] = {}
        try:
            parts = _split_tool_arguments(arg_body) if arg_body else []
            if len(parts) > self._limits.max_tool_args:
                raise _ScalarParseError(
                    LexFaultCode.TOO_MANY_TOOL_ARGS,
                    f"@tool {tool_name} has {len(parts)} args (limit {self._limits.max_tool_args})",
                )
            for item in parts:
                eq_idx = item.find("=")
                if eq_idx <= 0:
                    raise _ScalarParseError(
                        LexFaultCode.INVALID_TOOL_SYNTAX, f"Expected key=value argument, got: {item}"
                    )
                arg_key = item[:eq_idx].strip()
                arg_val_raw = item[eq_idx + 1 :].strip()
                if not _ARG_KEY_RE.match(arg_key) or arg_key in args:
                    raise _ScalarParseError(
                        LexFaultCode.INVALID_TOOL_SYNTAX, f"Invalid or duplicate argument key: {arg_key}"
                    )
                args[arg_key] = _parse_scalar(arg_val_raw)
        except _ScalarParseError as exc:
            tokens.append(
                LexToken(
                    kind=LexTokenKind.LEX_FAULT,
                    indent=self._tool_indent,
                    line_no=self._tool_start_line,
                    byte_offset=self._tool_start_byte,
                    key=tool_name,
                    raw_text=raw_tool[:200],
                    fault_code=exc.code,
                    detail=exc.detail,
                )
            )
            return

        tokens.append(
            LexToken(
                kind=LexTokenKind.TOOL_CALL,
                indent=self._tool_indent,
                line_no=self._tool_start_line,
                byte_offset=self._tool_start_byte,
                key=tool_name,
                value=tool_name,
                raw_text=raw_tool,
                tool_args=args,
            )
        )

    def _abort_tool_call(
        self,
        tokens: list[LexToken],
        detail: str,
        code: LexFaultCode = LexFaultCode.UNCLOSED_TOOL_CALL,
    ) -> None:
        raw_tool = "".join(self._tool_chars).strip()
        tokens.append(
            LexToken(
                kind=LexTokenKind.LEX_FAULT,
                indent=self._tool_indent,
                line_no=self._tool_start_line,
                byte_offset=self._tool_start_byte,
                raw_text=raw_tool[:200],
                fault_code=code,
                detail=detail,
            )
        )
        self._reset_tool_state()

    def _reset_tool_state(self) -> None:
        self._tool_active = False
        self._tool_chars.clear()
        self._tool_paren_depth = 0
        self._tool_quote = None
        self._tool_escape = False
