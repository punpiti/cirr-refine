"""Alignment primitives extracted from the pinned research engine.

Scoring, traceback coordinates and strand tie handling are unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass

import parasail

MATCH_SCORE = 2.0

_SW_MATRIX = parasail.matrix_create("ACGT", 2, -3)  # match=2, mismatch=-3: same defaults as before


_SW_GAP_OPEN = 5


_SW_GAP_EXTEND = 2


@dataclass
class LocalAlignment:
    score: float
    ref_start: int  # 0-indexed offset into the reference where alignment begins
    read_start: int
    ref_aligned: str  # gapped, aligned-region only
    read_aligned: str


_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def align_local(
    read: str, reference: str, try_reverse_complement: bool = False
) -> LocalAlignment | None:
    """Local Striped Smith-Waterman alignment of `read` onto `reference`
    (parasail, Farrar 2007 -- see module docstring).

    With `try_reverse_complement`, also align the reverse complement and keep
    the higher score (forward wins ties), matching the cirr-refine package.
    The returned alignment then describes whichever orientation won. The
    default stays forward-only so callers that predate strand handling are
    unchanged."""
    fwd = _align_local_one_strand(read, reference)
    if not try_reverse_complement:
        return fwd
    rev = _align_local_one_strand(reverse_complement(read), reference)
    if rev is None:
        return fwd
    if fwd is None or rev.score > fwd.score:
        return rev
    return fwd


def _align_local_one_strand(read: str, reference: str) -> LocalAlignment | None:
    res = parasail.sw_trace_striped_16(read, reference, _SW_GAP_OPEN, _SW_GAP_EXTEND, _SW_MATRIX)
    if res.score <= 0:
        return None
    tb = res.get_traceback("-")
    ref_aligned = tb.ref
    read_aligned = tb.query
    ref_ungapped_len = len(ref_aligned) - ref_aligned.count("-")
    read_ungapped_len = len(read_aligned) - read_aligned.count("-")
    ref_start = res.end_ref - ref_ungapped_len + 1
    read_start = res.end_query - read_ungapped_len + 1
    return LocalAlignment(
        score=float(res.score),
        ref_start=int(ref_start),
        read_start=int(read_start),
        ref_aligned=ref_aligned,
        read_aligned=read_aligned,
    )


def placement_observations(
    aln: LocalAlignment,
) -> tuple[dict[int, str], dict[int, str], int]:
    """Return reference-column calls, insertion-slot sequences, and ref end.

    Insertion slot ``p`` is immediately before reference coordinate ``p``;
    slot 0 precedes the reference and slot ``len(reference)`` follows it.
    Consecutive read bases aligned to reference gaps are kept in their aligned
    order so the structural update can construct combined-alignment columns.
    """
    calls: dict[int, str] = {}
    insertions: dict[int, list[str]] = {}
    ref_pos = aln.ref_start
    for ref_ch, read_ch in zip(aln.ref_aligned, aln.read_aligned):
        if ref_ch == "-":
            if read_ch != "-":
                insertions.setdefault(ref_pos, []).append(read_ch)
            continue
        calls[ref_pos] = read_ch  # read_ch may be "-" (deletion vote)
        ref_pos += 1
    return calls, {slot: "".join(seq) for slot, seq in insertions.items()}, ref_pos


def placement_base_calls(aln: LocalAlignment) -> dict[int, str]:
    """Map an alignment's calls onto existing reference coordinates only."""
    calls, _, _ = placement_observations(aln)
    return calls
