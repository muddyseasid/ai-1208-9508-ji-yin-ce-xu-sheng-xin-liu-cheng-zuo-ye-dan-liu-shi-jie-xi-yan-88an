from __future__ import annotations

import unicodedata
from array import array

from seq_bioflow_parser.utf8_barcode_decoder.contracts import (
    BarcodeLabelCheck,
    DecodedCharSpan,
    DecodeFault,
    DecodeFaultCode,
)

UTF8_BOM = b"\xef\xbb\xbf"
REPLACEMENT_CHAR = "\ufffd"
VALID_DNA_BASES = frozenset("ACGTN")


class IncrementalUtf8BarcodeDecoder:
    """Byte-incremental RFC 3629 UTF-8 decoder with split-BOM handling and exact offset tracking."""

    def __init__(self, strip_leading_bom: bool = True) -> None:
        self._strip_leading_bom = strip_leading_bom
        self._bom_stage_active = strip_leading_bom
        self._bom_pending = bytearray()
        self._bom_stripped = False

        self._seq_buf = bytearray()
        self._seq_start_byte = 0
        self._expected_len = 0
        self._second_lo = 0x80
        self._second_hi = 0xBF

        self._raw_bytes_fed = 0
        self._emitted_chars = 0
        self._fault_total = 0

    @property
    def bom_stripped(self) -> bool:
        return self._bom_stripped

    @property
    def total_bytes_fed(self) -> int:
        return self._raw_bytes_fed

    @property
    def total_chars_emitted(self) -> int:
        return self._emitted_chars

    @property
    def total_faults(self) -> int:
        return self._fault_total

    @property
    def has_pending_bytes(self) -> bool:
        return bool(self._bom_pending) or bool(self._seq_buf)

    def feed(self, chunk: bytes | bytearray | memoryview) -> DecodedCharSpan:
        data = bytes(chunk)
        start_char = self._emitted_chars
        start_byte = self._raw_bytes_fed
        chars: list[str] = []
        byte_starts: array[int] = array("i")
        faults: list[DecodeFault] = []
        bom_stripped_now = False

        idx = 0
        length = len(data)
        while idx < length:
            byte_val = data[idx]

            # Fast path: a run of strict ASCII bytes (0x00-0x7F) outside BOM
            # handling and with no multibyte sequence in progress decodes 1:1
            # to characters with byte offsets equal to the running cursor. This
            # covers essentially all runsheet content and avoids a Python
            # method call per byte while producing identical spans/offsets.
            if (
                byte_val <= 0x7F
                and not self._bom_stage_active
                and self._expected_len == 0
            ):
                run_end = idx + 1
                while run_end < length and data[run_end] <= 0x7F:
                    run_end += 1
                run = data[idx:run_end]
                base_offset = self._raw_bytes_fed
                chars.append(run.decode("ascii"))
                byte_starts.extend(range(base_offset, base_offset + len(run)))
                self._raw_bytes_fed += len(run)
                self._emitted_chars += len(run)
                idx = run_end
                continue

            cur_offset = self._raw_bytes_fed
            self._raw_bytes_fed += 1
            idx += 1

            if self._bom_stage_active:
                expected_bom_byte = UTF8_BOM[len(self._bom_pending)]
                if byte_val == expected_bom_byte:
                    self._bom_pending.append(byte_val)
                    if len(self._bom_pending) == 3:
                        self._bom_pending.clear()
                        self._bom_stage_active = False
                        self._bom_stripped = True
                        bom_stripped_now = True
                    continue
                self._bom_stage_active = False
                if self._bom_pending:
                    prefix = bytes(self._bom_pending)
                    self._bom_pending.clear()
                    prefix_start = cur_offset - len(prefix)
                    for offset_delta, prev_byte in enumerate(prefix):
                        self._consume_byte(
                            prev_byte, prefix_start + offset_delta, chars, byte_starts, faults
                        )

            self._consume_byte(byte_val, cur_offset, chars, byte_starts, faults)

        return DecodedCharSpan(
            text="".join(chars),
            char_byte_starts=byte_starts,
            start_char_offset=start_char,
            end_char_offset=self._emitted_chars,
            start_byte_offset=start_byte,
            end_byte_offset=self._raw_bytes_fed,
            bom_stripped=bom_stripped_now,
            faults=tuple(faults),
        )

    def flush(self) -> DecodedCharSpan:
        start_char = self._emitted_chars
        start_byte = self._raw_bytes_fed
        chars: list[str] = []
        byte_starts: array[int] = array("i")
        faults: list[DecodeFault] = []

        if self._bom_stage_active:
            self._bom_stage_active = False
            if self._bom_pending:
                prefix = bytes(self._bom_pending)
                self._bom_pending.clear()
                prefix_start = self._raw_bytes_fed - len(prefix)
                for offset_delta, prev_byte in enumerate(prefix):
                    self._consume_byte(
                        prev_byte, prefix_start + offset_delta, chars, byte_starts, faults
                    )

        if self._seq_buf:
            raw_hex = bytes(self._seq_buf).hex()
            self._emit_fault(
                DecodeFaultCode.EOF_TRUNCATED_SEQUENCE,
                self._seq_start_byte,
                raw_hex,
                f"Incomplete {self._expected_len}-byte UTF-8 sequence at EOF",
                chars,
                byte_starts,
                faults,
            )
            self._reset_sequence()

        return DecodedCharSpan(
            text="".join(chars),
            char_byte_starts=byte_starts,
            start_char_offset=start_char,
            end_char_offset=self._emitted_chars,
            start_byte_offset=start_byte,
            end_byte_offset=self._raw_bytes_fed,
            bom_stripped=False,
            faults=tuple(faults),
        )

    def _reset_sequence(self) -> None:
        self._seq_buf.clear()
        self._expected_len = 0
        self._second_lo = 0x80
        self._second_hi = 0xBF

    def _emit_char(
        self,
        ch: str,
        byte_offset: int,
        chars: list[str],
        byte_starts: "array[int]",
    ) -> None:
        chars.append(ch)
        byte_starts.append(byte_offset)
        self._emitted_chars += 1

    def _emit_fault(
        self,
        code: DecodeFaultCode,
        byte_offset: int,
        raw_hex: str,
        detail: str,
        chars: list[str],
        byte_starts: "array[int]",
        faults: list[DecodeFault],
    ) -> None:
        faults.append(
            DecodeFault(
                code=code,
                byte_offset=byte_offset,
                char_offset=self._emitted_chars,
                raw_hex=raw_hex,
                detail=detail,
            )
        )
        self._fault_total += 1
        self._emit_char(REPLACEMENT_CHAR, byte_offset, chars, byte_starts)

    def _consume_byte(
        self,
        byte_val: int,
        byte_offset: int,
        chars: list[str],
        byte_starts: "array[int]",
        faults: list[DecodeFault],
    ) -> None:
        if self._expected_len == 0:
            self._start_sequence(byte_val, byte_offset, chars, byte_starts, faults)
            return

        lo = self._second_lo if len(self._seq_buf) == 1 else 0x80
        hi = self._second_hi if len(self._seq_buf) == 1 else 0xBF
        if lo <= byte_val <= hi:
            self._seq_buf.append(byte_val)
            if len(self._seq_buf) == self._expected_len:
                decoded = bytes(self._seq_buf).decode("utf-8")
                self._emit_char(decoded, self._seq_start_byte, chars, byte_starts)
                self._reset_sequence()
            return

        lead = self._seq_buf[0]
        raw_hex = bytes(self._seq_buf).hex()
        if len(self._seq_buf) == 1 and lead == 0xED and 0xA0 <= byte_val <= 0xBF:
            fault_code = DecodeFaultCode.SURROGATE_CODEPOINT
            detail = "UTF-8 encoded UTF-16 surrogate half rejected"
        elif len(self._seq_buf) == 1 and (
            (lead == 0xE0 and 0x80 <= byte_val < 0xA0)
            or (lead == 0xF0 and 0x80 <= byte_val < 0x90)
        ):
            fault_code = DecodeFaultCode.OVERLONG_SEQUENCE
            detail = "Overlong UTF-8 multi-byte sequence rejected"
        elif 0x80 <= byte_val <= 0xBF:
            fault_code = DecodeFaultCode.INVALID_CONTINUATION
            detail = "Out-of-range UTF-8 continuation byte"
        else:
            fault_code = DecodeFaultCode.TRUNCATED_MULTIBYTE
            detail = "Incomplete UTF-8 sequence terminated by new byte"

        self._emit_fault(
            fault_code,
            self._seq_start_byte,
            raw_hex,
            detail,
            chars,
            byte_starts,
            faults,
        )
        self._reset_sequence()
        self._start_sequence(byte_val, byte_offset, chars, byte_starts, faults)

    def _start_sequence(
        self,
        byte_val: int,
        byte_offset: int,
        chars: list[str],
        byte_starts: "array[int]",
        faults: list[DecodeFault],
    ) -> None:
        if byte_val <= 0x7F:
            self._emit_char(chr(byte_val), byte_offset, chars, byte_starts)
            return
        if 0xC2 <= byte_val <= 0xDF:
            self._seq_buf.append(byte_val)
            self._seq_start_byte = byte_offset
            self._expected_len = 2
            self._second_lo, self._second_hi = 0x80, 0xBF
            return
        if 0xE0 <= byte_val <= 0xEF:
            self._seq_buf.append(byte_val)
            self._seq_start_byte = byte_offset
            self._expected_len = 3
            if byte_val == 0xE0:
                self._second_lo, self._second_hi = 0xA0, 0xBF
            elif byte_val == 0xED:
                self._second_lo, self._second_hi = 0x80, 0x9F
            else:
                self._second_lo, self._second_hi = 0x80, 0xBF
            return
        if 0xF0 <= byte_val <= 0xF4:
            self._seq_buf.append(byte_val)
            self._seq_start_byte = byte_offset
            self._expected_len = 4
            if byte_val == 0xF0:
                self._second_lo, self._second_hi = 0x90, 0xBF
            elif byte_val == 0xF4:
                self._second_lo, self._second_hi = 0x80, 0x8F
            else:
                self._second_lo, self._second_hi = 0x80, 0xBF
            return

        if 0x80 <= byte_val <= 0xBF:
            code = DecodeFaultCode.STRAY_CONTINUATION
            detail = "Unexpected UTF-8 continuation byte without leading byte"
        elif byte_val in (0xC0, 0xC1):
            code = DecodeFaultCode.OVERLONG_SEQUENCE
            detail = "Illegal overlong 2-byte UTF-8 lead byte"
        else:
            code = DecodeFaultCode.OUT_OF_RANGE_LEAD
            detail = "Byte exceeds RFC 3629 UTF-8 maximum lead range"
        self._emit_fault(code, byte_offset, f"{byte_val:02x}", detail, chars, byte_starts, faults)


def inspect_barcode_label(raw_label: str) -> BarcodeLabelCheck:
    """Validate and normalize sequencing index labels against fullwidth or combining artifacts."""
    has_combining = any(unicodedata.combining(ch) != 0 for ch in raw_label)
    nfkc = unicodedata.normalize("NFKC", raw_label)
    had_fullwidth = nfkc != raw_label
    normalized = nfkc.strip().upper()
    invalid = tuple(sorted({ch for ch in normalized if ch not in VALID_DNA_BASES}))
    return BarcodeLabelCheck(
        normalized=normalized,
        is_valid_dna=bool(normalized) and not invalid and not has_combining,
        has_combining_marks=has_combining,
        had_fullwidth_fold=had_fullwidth,
        invalid_chars=invalid,
    )
