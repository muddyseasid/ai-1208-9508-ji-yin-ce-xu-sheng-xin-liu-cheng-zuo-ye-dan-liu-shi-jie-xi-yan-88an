from __future__ import annotations

from array import array
from dataclasses import dataclass
from enum import Enum
from typing import Any, Sequence


class DecodeFaultCode(str, Enum):
    STRAY_CONTINUATION = "STRAY_CONTINUATION"
    OVERLONG_SEQUENCE = "OVERLONG_SEQUENCE"
    SURROGATE_CODEPOINT = "SURROGATE_CODEPOINT"
    OUT_OF_RANGE_LEAD = "OUT_OF_RANGE_LEAD"
    TRUNCATED_MULTIBYTE = "TRUNCATED_MULTIBYTE"
    INVALID_CONTINUATION = "INVALID_CONTINUATION"
    EOF_TRUNCATED_SEQUENCE = "EOF_TRUNCATED_SEQUENCE"


@dataclass(frozen=True, slots=True)
class DecodeFault:
    code: DecodeFaultCode
    byte_offset: int
    char_offset: int
    raw_hex: str
    detail: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "code": self.code.value,
            "byte_offset": self.byte_offset,
            "char_offset": self.char_offset,
            "raw_hex": self.raw_hex,
            "detail": self.detail,
        }


@dataclass(frozen=True, slots=True)
class DecodedCharSpan:
    text: str
    # Compact C-int array (4 bytes/entry) instead of a tuple of Python ints
    # (~32 bytes/entry), keeping peak memory flat on large batches.
    char_byte_starts: Sequence[int]
    start_char_offset: int
    end_char_offset: int
    start_byte_offset: int
    end_byte_offset: int
    bom_stripped: bool
    faults: tuple[DecodeFault, ...]

    def byte_offset_for(self, local_char_index: int) -> int:
        if 0 <= local_char_index < len(self.char_byte_starts):
            return int(self.char_byte_starts[local_char_index])
        return self.end_byte_offset

    def to_dict(self) -> dict[str, Any]:
        return {
            "text": self.text,
            "start_char_offset": self.start_char_offset,
            "end_char_offset": self.end_char_offset,
            "start_byte_offset": self.start_byte_offset,
            "end_byte_offset": self.end_byte_offset,
            "bom_stripped": self.bom_stripped,
            "fault_count": len(self.faults),
            "faults": [f.to_dict() for f in self.faults],
        }


@dataclass(frozen=True, slots=True)
class BarcodeLabelCheck:
    normalized: str
    is_valid_dna: bool
    has_combining_marks: bool
    had_fullwidth_fold: bool
    invalid_chars: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "normalized": self.normalized,
            "is_valid_dna": self.is_valid_dna,
            "has_combining_marks": self.has_combining_marks,
            "had_fullwidth_fold": self.had_fullwidth_fold,
            "invalid_chars": list(self.invalid_chars),
        }
