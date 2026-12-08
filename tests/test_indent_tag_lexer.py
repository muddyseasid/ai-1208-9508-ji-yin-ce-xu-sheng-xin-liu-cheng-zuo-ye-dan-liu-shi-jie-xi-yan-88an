from __future__ import annotations

import random
import unittest

from seq_bioflow_parser.indent_tag_lexer import (
    IndentTagLexer,
    LexerLimits,
    LexFaultCode,
    LexTokenKind,
)
from seq_bioflow_parser.utf8_barcode_decoder import IncrementalUtf8BarcodeDecoder


def _lex_with_chunks(raw: bytes, chunk_sizes: list[int]) -> list[dict]:
    dec = IncrementalUtf8BarcodeDecoder(strip_leading_bom=True)
    lex = IndentTagLexer()
    tokens = []
    pos = 0
    step = 0
    while pos < len(raw):
        sz = chunk_sizes[step % len(chunk_sizes)]
        span = dec.feed(raw[pos : pos + sz])
        tokens.extend(lex.feed_span(span))
        pos += sz
        step += 1
    eof_span = dec.flush()
    tokens.extend(lex.feed_span(eof_span))
    tokens.extend(lex.flush())
    return [t.to_dict() for t in tokens]


class TestIndentTagLexer(unittest.TestCase):
    def test_arbitrary_split_equivalence_single_byte_random_and_whole(self) -> None:
        script = (
            "---step: runsheet_header\r\n"
            "stage: header\r\n"
            "operator: \"林博士🧬\\u4e2d\\u6587\"\r\n"
            "read_budget: 45_000_000\r\n"
            "reads_counted: 12,450,000 # inline comment\r\n"
            "params:\r\n"
            "  threads: 16\r\n"
            "  regions:\r\n"
            "    - chr1\r\n"
            "    - \"chr17:100-200\"\r\n"
            "@bwa_mem(\r\n"
            "  ref=\"GRCh38.p14\",\r\n"
            "  rg_note=\"肿瘤\\\"配对\\\"(v2), lane=1\",\r\n"
            "  threads=16\r\n"
            ")\r\n"
        )
        raw = b"\xef\xbb\xbf" + script.encode("utf-8")
        rng = random.Random(2026)
        random_chunks = [rng.randint(1, 17) for _ in range(120)]

        whole = _lex_with_chunks(raw, [len(raw)])
        single = _lex_with_chunks(raw, [1])
        rand = _lex_with_chunks(raw, random_chunks)

        self.assertEqual(whole, single)
        self.assertEqual(whole, rand)
        self.assertEqual(whole[0]["kind"], LexTokenKind.STEP_MARKER.value)
        self.assertEqual(whole[0]["byte_offset"], 3)

    def test_crlf_split_across_chunk_boundary_keeps_line_numbers_exact(self) -> None:
        raw = b"---step: s1\r\nstage: qc\r\nlane: 2\r\n"
        cr_idx = raw.index(b"\r")
        dec = IncrementalUtf8BarcodeDecoder(strip_leading_bom=False)
        lex = IndentTagLexer()
        # Split strictly between \r and \n.
        toks = lex.feed_span(dec.feed(raw[: cr_idx + 1]))
        toks.extend(lex.feed_span(dec.feed(raw[cr_idx + 1 :])))
        toks.extend(lex.flush())
        self.assertEqual([t.line_no for t in toks], [1, 2, 3])
        self.assertEqual([t.key for t in toks], ["step", "stage", "lane"])

    def test_quoted_escapes_and_unicode_codepoint_sequences(self) -> None:
        lex = IndentTagLexer()
        toks = lex.feed_text(
            'note: "line1\\nline2\\t\\"q\\"\\\\\\u4e2d"\n'
            "single: 'it''s ok'\n"
            'bad_esc: "\\u12ZZ"\n'
        )
        toks.extend(lex.flush())
        self.assertEqual(toks[0].value, 'line1\nline2\t"q"\\中')
        self.assertEqual(toks[1].value, "it's ok")
        self.assertEqual(toks[2].kind, LexTokenKind.LEX_FAULT)
        self.assertEqual(toks[2].fault_code, LexFaultCode.INVALID_ESCAPE)

    def test_numeric_underscore_and_comma_thousands_separators(self) -> None:
        lex = IndentTagLexer()
        toks = lex.feed_text(
            "a: 45_000_000\n"
            "b: 12,450,000\n"
            "c: 94.65\n"
            "d: 1.5e-3\n"
            "e: 1,2\n"
            "f: true\n"
            "g: null\n"
        )
        toks.extend(lex.flush())
        values = {t.key: t.value for t in toks}
        self.assertEqual(values["a"], 45000000)
        self.assertEqual(values["b"], 12450000)
        self.assertAlmostEqual(values["c"], 94.65)
        self.assertAlmostEqual(values["d"], 0.0015)
        self.assertEqual(values["e"], "1,2")
        self.assertIs(values["f"], True)
        self.assertIsNone(values["g"])

    def test_multiline_tool_call_with_nested_quotes_and_commas(self) -> None:
        lex = IndentTagLexer()
        toks = lex.feed_text(
            '@gatk_haplotype(\n'
            '  ref="GRCh38.p14",\n'
            '  note="chr1,chr2 (high-conf)",\n'
            '  ploidy=2,\n'
            '  reads=1_200_000\n'
            ')\n'
        )
        toks.extend(lex.flush())
        self.assertEqual(len(toks), 1)
        self.assertEqual(toks[0].kind, LexTokenKind.TOOL_CALL)
        self.assertEqual(toks[0].key, "gatk_haplotype")
        self.assertEqual(toks[0].tool_args["note"], "chr1,chr2 (high-conf)")
        self.assertEqual(toks[0].tool_args["reads"], 1200000)

    def test_unclosed_tool_call_and_tab_indent_emit_lex_fault_and_recover(self) -> None:
        lex = IndentTagLexer()
        toks = lex.feed_text(
            "---step: bad_step\n"
            "\tbad_tab: 1\n"
            '@bwa_mem(ref="GRCh38.p14", threads=8\n'
            "---step: good_step\n"
            "stage: qc\n"
        )
        toks.extend(lex.flush())
        faults = [t for t in toks if t.kind == LexTokenKind.LEX_FAULT]
        self.assertEqual([f.fault_code for f in faults], [
            LexFaultCode.TAB_INDENT,
            LexFaultCode.UNCLOSED_TOOL_CALL,
        ])
        self.assertEqual(toks[-2].kind, LexTokenKind.STEP_MARKER)
        self.assertEqual(toks[-2].value, "good_step")
        self.assertEqual(toks[-1].key, "stage")

    def test_oversized_line_and_excessive_tool_args_rejected(self) -> None:
        lex = IndentTagLexer(limits=LexerLimits(max_line_chars=32, max_tool_args=2))
        toks = lex.feed_text(
            "long_field: " + "x" * 60 + "\n"
            "@bwa_mem(a=1, b=2, c=3)\n"
        )
        toks.extend(lex.flush())
        self.assertEqual(toks[0].fault_code, LexFaultCode.LINE_TOO_LONG)
        self.assertEqual(toks[1].fault_code, LexFaultCode.TOO_MANY_TOOL_ARGS)


if __name__ == "__main__":
    unittest.main()
