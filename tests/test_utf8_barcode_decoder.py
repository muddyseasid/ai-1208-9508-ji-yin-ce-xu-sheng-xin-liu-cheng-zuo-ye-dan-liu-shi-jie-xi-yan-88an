from __future__ import annotations

import unittest

from seq_bioflow_parser.utf8_barcode_decoder import (
    REPLACEMENT_CHAR,
    UTF8_BOM,
    DecodeFaultCode,
    IncrementalUtf8BarcodeDecoder,
    inspect_barcode_label,
)


class TestUtf8BarcodeDecoder(unittest.TestCase):
    def test_split_utf8_bom_stripping_and_false_bom_prefix(self) -> None:
        # Split true UTF-8 BOM 1 byte at a time before ASCII text.
        dec = IncrementalUtf8BarcodeDecoder(strip_leading_bom=True)
        raw = UTF8_BOM + b"---step: hdr\n"
        out_text: list[str] = []
        byte_starts: list[int] = []
        for idx in range(len(raw)):
            span = dec.feed(raw[idx : idx + 1])
            out_text.append(span.text)
            byte_starts.extend(span.char_byte_starts)
        tail = dec.flush()
        out_text.append(tail.text)
        byte_starts.extend(tail.char_byte_starts)

        self.assertTrue(dec.bom_stripped)
        self.assertEqual("".join(out_text), "---step: hdr\n")
        self.assertEqual(byte_starts[0], 3)

        # False BOM prefix: fullwidth colon '：' is EF BC 9A (shares first byte EF with BOM).
        dec_false = IncrementalUtf8BarcodeDecoder(strip_leading_bom=True)
        false_raw = "：A".encode("utf-8")
        reconstructed = []
        starts_false = []
        for idx in range(len(false_raw)):
            sp = dec_false.feed(false_raw[idx : idx + 1])
            reconstructed.append(sp.text)
            starts_false.extend(sp.char_byte_starts)
        self.assertFalse(dec_false.bom_stripped)
        self.assertEqual("".join(reconstructed), "：A")
        self.assertEqual(starts_false, [0, 3])

    def test_split_multibyte_emoji_and_invalid_continuation_offsets(self) -> None:
        # Contains 3-byte CJK, 4-byte Emoji, combining acute accent, stray continuation 0x80, and truncated 3-byte sequence before 'Z'.
        raw = "林🧬e\u0301".encode("utf-8") + b"\x80" + b"\xe4\xb8Z"
        dec_one = IncrementalUtf8BarcodeDecoder(strip_leading_bom=False)
        chars_one: list[str] = []
        offsets_one: list[int] = []
        faults_one = []
        for i in range(len(raw)):
            sp = dec_one.feed(raw[i : i + 1])
            chars_one.append(sp.text)
            offsets_one.extend(sp.char_byte_starts)
            faults_one.extend(sp.faults)
        sp_end = dec_one.flush()
        chars_one.append(sp_end.text)
        offsets_one.extend(sp_end.char_byte_starts)
        faults_one.extend(sp_end.faults)

        dec_all = IncrementalUtf8BarcodeDecoder(strip_leading_bom=False)
        sp_all = dec_all.feed(raw)
        sp_all_eof = dec_all.flush()

        text_one = "".join(chars_one)
        text_all = sp_all.text + sp_all_eof.text
        self.assertEqual(text_one, text_all)
        self.assertEqual(offsets_one, list(sp_all.char_byte_starts) + list(sp_all_eof.char_byte_starts))
        self.assertEqual(text_one, f"林🧬e\u0301{REPLACEMENT_CHAR}{REPLACEMENT_CHAR}Z")
        # Exact raw byte offsets: 林=0(3B), 🧬=3(4B), e=7(1B), \u0301=8(2B), 0x80=10(1B), e4b8=11(2B), Z=13(1B)
        self.assertEqual(offsets_one, [0, 3, 7, 8, 10, 11, 13])
        self.assertEqual([f.code for f in faults_one], [
            DecodeFaultCode.STRAY_CONTINUATION,
            DecodeFaultCode.TRUNCATED_MULTIBYTE,
        ])

    def test_single_byte_vs_whole_stream_cjk_combining_equivalence(self) -> None:
        sample = "测序样本🧪_αβγ_e\u0301_ATCG".encode("utf-8")
        dec_whole = IncrementalUtf8BarcodeDecoder()
        span_w = dec_whole.feed(sample)
        dec_byte = IncrementalUtf8BarcodeDecoder()
        collected = []
        offsets = []
        for idx in range(len(sample)):
            sp = dec_byte.feed(sample[idx : idx + 1])
            collected.append(sp.text)
            offsets.extend(sp.char_byte_starts)
        self.assertEqual("".join(collected), span_w.text)
        self.assertEqual(offsets, list(span_w.char_byte_starts))
        self.assertEqual(dec_byte.total_faults, 0)

    def test_overlong_and_surrogate_sequences_replaced_without_swallowing_ascii(self) -> None:
        # 0xC0 0xAF (overlong '/'), 0xED 0xA0 0x80 (UTF-16 surrogate), followed by "OK".
        raw = b"\xc0\xaf\xed\xa0\x80OK"
        dec = IncrementalUtf8BarcodeDecoder(strip_leading_bom=False)
        sp = dec.feed(raw)
        self.assertTrue(sp.text.endswith("OK"))
        codes = {f.code for f in sp.faults}
        self.assertIn(DecodeFaultCode.OVERLONG_SEQUENCE, codes)
        self.assertIn(DecodeFaultCode.SURROGATE_CODEPOINT, codes)

    def test_eof_flush_reports_truncated_multibyte_and_partial_bom(self) -> None:
        dec1 = IncrementalUtf8BarcodeDecoder(strip_leading_bom=True)
        sp1 = dec1.feed(b"\xef\xbb")
        self.assertEqual(sp1.text, "")
        self.assertTrue(dec1.has_pending_bytes)
        eof1 = dec1.flush()
        self.assertEqual(eof1.text, REPLACEMENT_CHAR)
        self.assertEqual(eof1.faults[0].code, DecodeFaultCode.EOF_TRUNCATED_SEQUENCE)

        dec2 = IncrementalUtf8BarcodeDecoder(strip_leading_bom=False)
        dec2.feed(b"AB\xf0\x9f\xa7")
        eof2 = dec2.flush()
        self.assertEqual(eof2.text, REPLACEMENT_CHAR)
        self.assertEqual(eof2.faults[0].byte_offset, 2)

    def test_barcode_label_inspection_detects_fullwidth_and_combining_marks(self) -> None:
        clean = inspect_barcode_label("atcgttcg")
        self.assertTrue(clean.is_valid_dna)
        self.assertEqual(clean.normalized, "ATCGTTCG")
        self.assertFalse(clean.had_fullwidth_fold)

        fullwidth = inspect_barcode_label("ＡＴＣＧＴＴＣＧ")
        self.assertTrue(fullwidth.had_fullwidth_fold)
        self.assertEqual(fullwidth.normalized, "ATCGTTCG")

        dirty = inspect_barcode_label("ATC\u0301GXYZ")
        self.assertFalse(dirty.is_valid_dna)
        self.assertTrue(dirty.has_combining_marks)
        self.assertEqual(dirty.invalid_chars, ("X", "Y", "Z", "Ć"))

    def test_midstream_bom_codepoint_preserved_after_header(self) -> None:
        raw = UTF8_BOM + b"A" + UTF8_BOM + b"B"
        dec = IncrementalUtf8BarcodeDecoder(strip_leading_bom=True)
        sp = dec.feed(raw)
        self.assertTrue(dec.bom_stripped)
        self.assertEqual(sp.text, "A\ufeffB")
        self.assertEqual(tuple(sp.char_byte_starts), (3, 4, 7))


if __name__ == "__main__":
    unittest.main()
