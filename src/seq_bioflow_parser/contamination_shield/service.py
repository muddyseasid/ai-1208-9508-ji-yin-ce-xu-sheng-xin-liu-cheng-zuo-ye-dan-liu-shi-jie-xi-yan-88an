from __future__ import annotations

import re
from typing import Any

from seq_bioflow_parser.bio_pipeline_fsm.contracts import PipelineStage, PipelineStepFrame
from seq_bioflow_parser.contamination_shield.barcode_orientation import (
    LaneBarcodeIndex,
    end_orientation_match,
)
from seq_bioflow_parser.contamination_shield.contracts import (
    RULE_PRIORITY_RANK,
    BarcodeCandidate,
    RuleViolation,
    ShieldVerdict,
    ViolationCode,
)
from seq_bioflow_parser.runsheet_wal_catalog.contracts import CatalogPolicySnapshot
from seq_bioflow_parser.runsheet_wal_catalog.service import RunsheetWalCatalog

_STRICT_DNA_RE = re.compile(r"^[ACGT]{6,16}$")
_SHELL_META_RE = re.compile(r"[;&|`$<>]")
_EXEC_GENOME_REQUIRED_STAGES = frozenset(
    {
        PipelineStage.ALIGN,
        PipelineStage.VARIANT_CALL,
        PipelineStage.ANNOTATION,
        PipelineStage.DISPATCH,
    }
)


def dna_hamming_distance(seq_a: str, seq_b: str) -> int:
    """Compute base-level Hamming distance between two DNA barcode strings."""
    a = seq_a.strip().upper()
    b = seq_b.strip().upper()
    shared = min(len(a), len(b))
    mismatches = sum(1 for idx in range(shared) if a[idx] != b[idx])
    return mismatches + abs(len(a) - len(b))


def dual_index_distance(i7_a: str, i5_a: str, i7_b: str, i5_b: str) -> int:
    """Combined dual-index (i7 + i5) mismatch distance for lane collision guarding."""
    d_i7 = dna_hamming_distance(i7_a, i7_b)
    if not i5_a and not i5_b:
        return d_i7
    d_i5 = dna_hamming_distance(i5_a, i5_b)
    return d_i7 + d_i5


def _as_float(value: Any) -> float | None:
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    return None


def _as_int(value: Any) -> int | None:
    if isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    return None


class ContaminationShield:
    """Multi-rule bioinformatics contamination, dual-index barcode collision, and version shield."""

    def __init__(
        self,
        catalog: RunsheetWalCatalog,
        lane_index: LaneBarcodeIndex | None = None,
        enable_hamming_scan: bool = True,
    ) -> None:
        self._catalog = catalog
        # Optional O(1) exact end-orientation index shared with the admission
        # arbiter; when absent the pool scan below still enforces every rule.
        self._lane_index = lane_index
        # The legacy full-pool Hamming scan is O(n^2) and redundant with the
        # mandatory exact end-orientation index on the indexed production path.
        # It stays enabled for standalone/back-compat shield usage.
        self._enable_hamming_scan = enable_hamming_scan

    @property
    def lane_index(self) -> LaneBarcodeIndex | None:
        return self._lane_index

    def evaluate_frame(
        self,
        frame: PipelineStepFrame,
        run_id: str,
        bound_catalog: CatalogPolicySnapshot,
        session_barcodes: list[BarcodeCandidate] | None = None,
    ) -> ShieldVerdict:
        violations: list[RuleViolation] = []
        self._check_version_lock(frame, bound_catalog, violations)
        barcode_candidate, min_hamming = self._check_barcode_collisions(
            frame, run_id, bound_catalog, session_barcodes or [], violations
        )
        self._check_contamination_thresholds(frame, bound_catalog, violations)
        self._check_tool_policies(frame, bound_catalog, violations)
        self._check_phred_quality(frame, bound_catalog, violations)

        violations.sort(key=lambda item: (-item.priority, item.code.value, item.detail))
        primary = violations[0].code if violations else None
        return ShieldVerdict(
            allowed=not violations,
            primary_reason=primary,
            violations=tuple(violations),
            checked_genome_version=bound_catalog.genome_version,
            checked_revision=bound_catalog.revision,
            min_observed_hamming=min_hamming,
            barcode_candidate=barcode_candidate,
        )

    def _add_violation(
        self,
        violations: list[RuleViolation],
        code: ViolationCode,
        detail: str,
        evidence: dict[str, Any] | None = None,
    ) -> None:
        violations.append(
            RuleViolation(
                code=code,
                priority=RULE_PRIORITY_RANK[code],
                detail=detail,
                evidence=evidence or {},
            )
        )

    def _check_version_lock(
        self,
        frame: PipelineStepFrame,
        bound_catalog: CatalogPolicySnapshot,
        violations: list[RuleViolation],
    ) -> None:
        active = self._catalog.get_active_catalog()
        if active.revision != bound_catalog.revision:
            self._add_violation(
                violations,
                ViolationCode.VERSION_MISMATCH,
                f"Session bound revision {bound_catalog.revision} lags behind active revision {active.revision}",
                {"bound_revision": bound_catalog.revision, "active_revision": active.revision},
            )

        declared_genome = frame.fields.get("ref_genome")
        if frame.stage in _EXEC_GENOME_REQUIRED_STAGES and not declared_genome:
            self._add_violation(
                violations,
                ViolationCode.VERSION_MISMATCH,
                f"Stage '{frame.stage.value}' requires explicit ref_genome matching {bound_catalog.genome_version}",
                {"expected_genome": bound_catalog.genome_version},
            )
        elif declared_genome is not None and str(declared_genome) != bound_catalog.genome_version:
            self._add_violation(
                violations,
                ViolationCode.VERSION_MISMATCH,
                f"Declared ref_genome '{declared_genome}' mismatches locked '{bound_catalog.genome_version}'",
                {
                    "declared_genome": str(declared_genome),
                    "expected_genome": bound_catalog.genome_version,
                },
            )

        for tc in frame.tool_calls:
            tool_ref = tc.arguments.get("ref")
            if tool_ref is not None and str(tool_ref) != bound_catalog.genome_version:
                self._add_violation(
                    violations,
                    ViolationCode.VERSION_MISMATCH,
                    f"Tool @{tc.tool_name} ref='{tool_ref}' mismatches locked '{bound_catalog.genome_version}'",
                    {"tool": tc.tool_name, "tool_ref": str(tool_ref)},
                )

    def _check_barcode_collisions(
        self,
        frame: PipelineStepFrame,
        run_id: str,
        bound_catalog: CatalogPolicySnapshot,
        session_barcodes: list[BarcodeCandidate],
        violations: list[RuleViolation],
    ) -> tuple[BarcodeCandidate | None, int | None]:
        raw_i7 = frame.fields.get("i7_index")
        raw_i5 = frame.fields.get("i5_index")
        sample_id = str(frame.fields.get("sample_id") or "")
        lane_val = _as_int(frame.fields.get("lane"))
        needs_barcode = frame.stage in (PipelineStage.ALIGN, PipelineStage.VARIANT_CALL)

        if raw_i7 is None and not needs_barcode:
            return None, None

        # Sealing contract: a barcode-bearing execution sample missing either
        # dual-index end is isolated rather than admitted half-reported.
        if needs_barcode and (raw_i7 is None or raw_i5 in (None, "")):
            missing_ends: list[str] = []
            if raw_i7 is None:
                missing_ends.append("i7_index")
            if raw_i5 in (None, ""):
                missing_ends.append("i5_index")
            self._add_violation(
                violations,
                ViolationCode.BARCODE_END_MISSING,
                f"Stage '{frame.stage.value}' sample '{sample_id or '<unknown>'}' sealed without "
                f"required barcode end(s): {', '.join(missing_ends)}",
                {"sample_id": sample_id, "missing_ends": tuple(missing_ends)},
            )
            return None, None

        i7 = str(raw_i7).strip().upper()
        i5 = str(raw_i5).strip().upper() if raw_i5 is not None else ""
        if not _STRICT_DNA_RE.match(i7) or (i5 and not _STRICT_DNA_RE.match(i5)):
            self._add_violation(
                violations,
                ViolationCode.BARCODE_COLLISION,
                f"Malformed DNA dual-index sequence (i7='{i7}', i5='{i5}')",
                {"i7_index": i7, "i5_index": i5, "sample_id": sample_id},
            )
            return None, None

        lane = lane_val if lane_val is not None else 1
        candidate = BarcodeCandidate(
            run_id=run_id,
            lane=lane,
            sample_id=sample_id or f"anon_{frame.step_seq}",
            i7_index=i7,
            i5_index=i5,
        )

        # Fast O(1) exact end-orientation check against every admitted barcode
        # (in-session and historically persisted) via the shared lane index.
        if self._lane_index is not None:
            collision = self._lane_index.probe(lane, i7, i5)
            if collision is not None:
                holder = collision.holder
                # Same sample reusing its own end at a later stage is legal.
                if not (holder.run_id == run_id and holder.sample_id == candidate.sample_id):
                    self._add_violation(
                        violations,
                        ViolationCode.BARCODE_COLLISION,
                        f"Lane {lane} end-orientation collision: sample '{candidate.sample_id}' "
                        f"{collision.matched_end} matches '{holder.sample_id}' ({holder.run_id}) "
                        f"via {collision.orientation}; same/reverse-complement end cannot share a lane",
                        {
                            "lane": lane,
                            "sample_id": candidate.sample_id,
                            "conflicting_sample": holder.sample_id,
                            "conflicting_run": holder.run_id,
                            "matched_end": collision.matched_end,
                            "orientation": collision.orientation,
                            "min_required": bound_catalog.min_hamming_distance,
                        },
                    )

        # Mid-run barcode switches are still detected from the in-session
        # accepted pool even on the indexed fast path.
        for entry in session_barcodes:
            if entry.lane != lane:
                continue
            if entry.run_id == run_id and entry.sample_id == candidate.sample_id:
                if entry.i7_index == i7 and entry.i5_index == i5:
                    continue
                self._add_violation(
                    violations,
                    ViolationCode.BARCODE_COLLISION,
                    f"Sample '{candidate.sample_id}' switched barcode mid-run from "
                    f"{entry.i7_index}+{entry.i5_index} to {i7}+{i5}",
                    {"sample_id": candidate.sample_id, "lane": lane},
                )

        # Indexed production path: exact end-orientation collisions are already
        # resolved in O(1), so skip the O(n^2) Hamming pool scan.
        if self._lane_index is not None and not self._enable_hamming_scan:
            return candidate, None

        existing_pool: list[BarcodeCandidate] = []
        seen_keys: set[tuple[str, int, str, str, str]] = set()
        for entry in session_barcodes:
            key = (entry.run_id, entry.lane, entry.sample_id, entry.i7_index, entry.i5_index)
            if key not in seen_keys:
                seen_keys.add(key)
                existing_pool.append(entry)
        for persisted in self._catalog.list_barcodes(lane=lane):
            key = (
                persisted.run_id,
                persisted.lane,
                persisted.sample_id,
                persisted.i7_index,
                persisted.i5_index,
            )
            if key not in seen_keys:
                seen_keys.add(key)
                existing_pool.append(
                    BarcodeCandidate(
                        run_id=persisted.run_id,
                        lane=persisted.lane,
                        sample_id=persisted.sample_id,
                        i7_index=persisted.i7_index,
                        i5_index=persisted.i5_index,
                    )
                )

        min_dist: int | None = None
        exact_collision_seen = self._lane_index is not None and any(
            v.code is ViolationCode.BARCODE_COLLISION for v in violations
        )
        for other in existing_pool:
            if other.lane != candidate.lane:
                continue
            if other.run_id == candidate.run_id and other.sample_id == candidate.sample_id:
                if other.i7_index == candidate.i7_index and other.i5_index == candidate.i5_index:
                    continue
                self._add_violation(
                    violations,
                    ViolationCode.BARCODE_COLLISION,
                    f"Sample '{candidate.sample_id}' switched barcode mid-run from "
                    f"{other.i7_index}+{other.i5_index} to {candidate.i7_index}+{candidate.i5_index}",
                    {"sample_id": candidate.sample_id, "lane": candidate.lane},
                )
                continue

            dist = dual_index_distance(
                candidate.i7_index, candidate.i5_index, other.i7_index, other.i5_index
            )
            if min_dist is None or dist < min_dist:
                min_dist = dist

            # The shared O(1) lane index already reports exact end-orientation
            # collisions; avoid an O(n^2) string re-scan on that hot path.
            if self._lane_index is None:
                end_match = end_orientation_match(
                    candidate.i7_index, candidate.i5_index, other.i7_index, other.i5_index
                )
                if end_match is not None:
                    end_of_candidate, end_label = end_match
                    self._add_violation(
                        violations,
                        ViolationCode.BARCODE_COLLISION,
                        f"Lane {candidate.lane} end-orientation collision between sample "
                        f"'{candidate.sample_id}' and '{other.sample_id}' ({other.run_id}): "
                        f"{end_of_candidate} matches {end_label}; same/reverse-complement end cannot share a lane",
                        {
                            "lane": candidate.lane,
                            "sample_id": candidate.sample_id,
                            "conflicting_sample": other.sample_id,
                            "conflicting_run": other.run_id,
                            "matched_end": end_of_candidate,
                            "orientation": end_label,
                            "hamming_distance": dist,
                            "min_required": bound_catalog.min_hamming_distance,
                        },
                    )
                    continue

            # An exact collision already implies Hamming distance 0; emit only
            # one BARCODE_COLLISION ticket per conflicting sample.
            if dist < bound_catalog.min_hamming_distance and not (
                exact_collision_seen and dist == 0
            ):
                self._add_violation(
                    violations,
                    ViolationCode.BARCODE_COLLISION,
                    f"Lane {candidate.lane} dual-index collision (Hamming={dist} < {bound_catalog.min_hamming_distance}) "
                    f"between sample '{candidate.sample_id}' and '{other.sample_id}' ({other.run_id})",
                    {
                        "lane": candidate.lane,
                        "hamming_distance": dist,
                        "min_required": bound_catalog.min_hamming_distance,
                        "sample_id": candidate.sample_id,
                        "conflicting_sample": other.sample_id,
                        "conflicting_run": other.run_id,
                    },
                )
        return candidate, min_dist

    def _check_contamination_thresholds(
        self,
        frame: PipelineStepFrame,
        bound_catalog: CatalogPolicySnapshot,
        violations: list[RuleViolation],
    ) -> None:
        contam = _as_float(frame.fields.get("contamination_rate"))
        if contam is not None and contam > bound_catalog.max_contamination_rate:
            self._add_violation(
                violations,
                ViolationCode.CONTAMINATION_EXCEEDED,
                f"Sample contamination_rate {contam:.4f} exceeds cap {bound_catalog.max_contamination_rate:.4f}",
                {"contamination_rate": contam, "limit": bound_catalog.max_contamination_rate},
            )

        chim = _as_float(frame.fields.get("chimerism_pct"))
        if chim is not None and chim > bound_catalog.max_chimerism_pct:
            self._add_violation(
                violations,
                ViolationCode.CONTAMINATION_EXCEEDED,
                f"Sample chimerism_pct {chim:.2f}% exceeds cap {bound_catalog.max_chimerism_pct:.2f}%",
                {"chimerism_pct": chim, "limit": bound_catalog.max_chimerism_pct},
            )

        sample_id = str(frame.fields.get("sample_id") or "")
        is_ntc = sample_id.upper().startswith("NTC") or bool(frame.fields.get("is_negative_control"))
        reads = _as_int(frame.fields.get("reads_counted"))
        if is_ntc and reads is not None and reads > bound_catalog.ntc_max_reads:
            self._add_violation(
                violations,
                ViolationCode.CONTAMINATION_EXCEEDED,
                f"Negative control '{sample_id}' leaked {reads} reads (max {bound_catalog.ntc_max_reads})",
                {"sample_id": sample_id, "reads_counted": reads, "limit": bound_catalog.ntc_max_reads},
            )

    def _check_tool_policies(
        self,
        frame: PipelineStepFrame,
        bound_catalog: CatalogPolicySnapshot,
        violations: list[RuleViolation],
    ) -> None:
        allowed = set(bound_catalog.allowed_tools)
        for tc in frame.tool_calls:
            if tc.tool_name not in allowed:
                self._add_violation(
                    violations,
                    ViolationCode.TOOL_POLICY_VIOLATION,
                    f"Tool '@{tc.tool_name}' is not permitted under catalog revision {bound_catalog.revision}",
                    {"tool": tc.tool_name},
                )
            threads = tc.arguments.get("threads")
            if threads is not None:
                if isinstance(threads, bool) or not isinstance(threads, int) or not (1 <= threads <= 128):
                    self._add_violation(
                        violations,
                        ViolationCode.TOOL_POLICY_VIOLATION,
                        f"Tool '@{tc.tool_name}' invalid threads parameter: {threads}",
                        {"tool": tc.tool_name, "threads": threads},
                    )
            ploidy = tc.arguments.get("ploidy")
            if ploidy is not None:
                if isinstance(ploidy, bool) or not isinstance(ploidy, int) or not (1 <= ploidy <= 4):
                    self._add_violation(
                        violations,
                        ViolationCode.TOOL_POLICY_VIOLATION,
                        f"Tool '@{tc.tool_name}' invalid ploidy parameter: {ploidy}",
                        {"tool": tc.tool_name, "ploidy": ploidy},
                    )
            for arg_key, arg_val in tc.arguments.items():
                if isinstance(arg_val, str) and _SHELL_META_RE.search(arg_val):
                    self._add_violation(
                        violations,
                        ViolationCode.TOOL_POLICY_VIOLATION,
                        f"Tool '@{tc.tool_name}' argument '{arg_key}' contains disallowed shell metacharacter",
                        {"tool": tc.tool_name, "arg_key": arg_key},
                    )

    def _check_phred_quality(
        self,
        frame: PipelineStepFrame,
        bound_catalog: CatalogPolicySnapshot,
        violations: list[RuleViolation],
    ) -> None:
        if frame.stage in (PipelineStage.HEADER, PipelineStage.QC):
            return
        q30 = _as_float(frame.fields.get("phred_q30"))
        if q30 is not None and q30 < bound_catalog.min_phred_q30:
            self._add_violation(
                violations,
                ViolationCode.PHRED_Q30_LOW,
                f"Execution step phred_q30 {q30:.2f} falls below minimum {bound_catalog.min_phred_q30:.2f}",
                {"phred_q30": q30, "min_phred_q30": bound_catalog.min_phred_q30},
            )
