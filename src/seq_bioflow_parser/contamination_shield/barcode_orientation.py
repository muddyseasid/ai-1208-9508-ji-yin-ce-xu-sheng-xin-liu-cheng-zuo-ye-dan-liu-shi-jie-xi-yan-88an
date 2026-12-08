"""Dual-index barcode orientation helpers and the O(1) per-lane collision index.

Admission rule (sealing contract): two *different* samples multiplexed on the
same lane may never be admitted together when **any one end** of one sample's
dual index is equal to, or the reverse complement of, any end of the other
sample's dual index. Indexed sequencing reads can surface an end in either
orientation (i7/i5 may also be crossed between workflows), so for sample A
with ends (i7_A, i5_A) and sample B with ends (i7_B, i5_B) the blocked
condition is:

    i7_A in {i7_B, rc(i7_B), i5_B, rc(i5_B)}  or
    i5_A in {i7_B, rc(i7_B), i5_B, rc(i5_B)}

The :class:`LaneBarcodeIndex` stores both orientations of every admitted end
and answers probes with dictionary lookups instead of scanning the whole
historical ledger (which made the old check O(n^2) on large batches).
"""

from __future__ import annotations

from dataclasses import dataclass
from threading import RLock
from typing import Iterable

_RC_TABLE = str.maketrans("ACGT", "TGCA")
_BARCODE_STAGES: frozenset[str] = frozenset({"align", "variant_call"})


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of an ACGT DNA string.

    Non-ACGT characters (already validated upstream) are passed through so the
    function stays total; callers only feed strict ``^[ACGT]{6,16}$`` barcodes.
    """
    return seq.translate(_RC_TABLE)[::-1]


def is_barcode_stage(stage_value: str) -> bool:
    """True when a stage frame is required to carry a complete dual index."""
    return stage_value in _BARCODE_STAGES


@dataclass(frozen=True, slots=True)
class IndexedBarcode:
    """A barcode admitted into a lane, with the orientation that matched it."""

    run_id: str
    lane: int
    sample_id: str
    i7_index: str
    i5_index: str
    session_id: str = ""


@dataclass(frozen=True, slots=True)
class IndexCollision:
    """Exact end-orientation match detected by :class:`LaneBarcodeIndex`."""

    holder: IndexedBarcode
    matched_end: str
    orientation: str


def end_orientation_match(
    i7_a: str,
    i5_a: str,
    i7_b: str,
    i5_b: str,
) -> tuple[str, str] | None:
    """Return ``(end_of_a, orientation_label)`` when two dual-index pairs clash.

    Empty ends are ignored (a missing end cannot be claimed as a match). The
    label is either ``"<end_b>"`` for an exact equality or ``"rc(<end_b>)"``
    when the reverse complement of B's end equals A's end.
    """
    a_ends = (("i7", i7_a), ("i5", i5_a))
    b_ends = (("i7", i7_b), ("i5", i5_b))
    for end_a, value_a in a_ends:
        if not value_a:
            continue
        for end_b, value_b in b_ends:
            if not value_b:
                continue
            if value_a == value_b:
                return end_a, end_b
            if value_a == reverse_complement(value_b):
                return end_a, f"rc({end_b})"
    return None


class LaneBarcodeIndex:
    """Thread-safe, lane-partitioned exact end-match index for dual indexes.

    Memory stays O(admitted barcodes): each admission inserts at most four
    short string keys that point at a single shared holder identity, plus one
    compact holder record per distinct sample. Probes are O(1) dictionary
    lookups, removing the per-frame ledger scan that dominated big batch
    admission.
    """

    def __init__(self) -> None:
        self._lock = RLock()
        # lane -> {raw end sequence -> holder identity tuple}. Only the raw
        # (non-complemented) ends are stored; reverse-complement matches are
        # resolved at probe time, halving the retained string table.
        self._end_maps: dict[int, dict[str, tuple[str, str]]] = {}
        # lane -> {holder identity -> IndexedBarcode} (one object per sample)
        self._holders_by_lane: dict[int, dict[tuple[str, str], IndexedBarcode]] = {}

    def add(self, barcode: IndexedBarcode) -> None:
        with self._lock:
            end_map = self._end_maps.setdefault(barcode.lane, {})
            holders = self._holders_by_lane.setdefault(barcode.lane, {})
            identity = (barcode.run_id, barcode.sample_id)
            holders.setdefault(identity, barcode)
            # First claimant wins; replays/retries keep the original owner.
            if barcode.i7_index:
                end_map.setdefault(barcode.i7_index, identity)
            if barcode.i5_index:
                end_map.setdefault(barcode.i5_index, identity)

    def add_many(self, barcodes: Iterable[IndexedBarcode]) -> None:
        for barcode in barcodes:
            self.add(barcode)

    def remove(self, barcode: IndexedBarcode) -> None:
        """Roll back a tentative admission (e.g. when the WAL commit is fenced).

        Entries claimed by another holder are preserved; only the exact
        ``barcode`` identity loses its keys.
        """
        with self._lock:
            end_map = self._end_maps.get(barcode.lane)
            holders = self._holders_by_lane.get(barcode.lane)
            if end_map is None or holders is None:
                return
            identity = (barcode.run_id, barcode.sample_id)
            holders.pop(identity, None)
            for value in (barcode.i7_index, barcode.i5_index):
                if value and end_map.get(value) == identity:
                    del end_map[value]

    def probe(self, lane: int, i7: str, i5: str) -> IndexCollision | None:
        """Return the first exact end-orientation collision on ``lane`` if any.

        A probe end collides when it equals a stored raw end, or when its
        reverse complement equals a stored raw end (the stored end's RC equals
        the probe end — the two orientations of the same sequence).
        """
        with self._lock:
            end_map = self._end_maps.get(lane)
            holders = self._holders_by_lane.get(lane)
            if not end_map or not holders:
                return None
            for end_name, value in (("i7", i7), ("i5", i5)):
                if not value:
                    continue
                identity = end_map.get(value)
                orientation = None
                if identity is None:
                    rc_value = reverse_complement(value)
                    identity = end_map.get(rc_value)
                    if identity is not None:
                        orientation = "reverse_complement"
                else:
                    orientation = "exact"
                if identity is None:
                    continue
                holder = holders.get(identity)
                if holder is None:
                    continue
                label = self._orientation_label(value, holder, orientation)
                return IndexCollision(holder=holder, matched_end=end_name, orientation=label)
            return None

    @staticmethod
    def _orientation_label(value: str, holder: IndexedBarcode, match_kind: str) -> str:
        for end_name, raw in (("i7", holder.i7_index), ("i5", holder.i5_index)):
            if value == raw:
                return end_name
            if value == reverse_complement(raw):
                return f"rc({end_name})"
        return match_kind

    def lane_size(self, lane: int) -> int:
        """Number of distinct admitted samples tracked for a lane."""
        with self._lock:
            return len(self._holders_by_lane.get(lane, ()))

    def __len__(self) -> int:
        with self._lock:
            return sum(len(holders) for holders in self._holders_by_lane.values())
