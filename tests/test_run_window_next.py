"""A read showing the run's next base at a guard-masked base is told by the base past it.

Where the guard masks the first base past the event's run, a read showing the run's next base there
(T after a run of T) is the called allele with the run one unit longer, or the called allele with
the guard's recurring change at that base equal to T. That base alone does not tell them apart. The
first base past it where the two differ does: a read that reads it confidently and shows the called
allele's own base there carries the second and is judged as without the rule; a read that stops
short of it, reads it poorly, or shows another base there stays depth only.

The shapes are those of `test_run_window_contract.py` (a delins before 8 T, an insertion in 8 T, each
with 12 reads carrying a guard-masked SNV at the base past the run), counted under both read judges.
"""

import pytest
from helpers import make_read
from test_run_window_contract import SHAPES, _align, _flank, _masked_past_run_world, _World
from test_run_window_judge import PATHS, _counted


def _past_run(w, kind):
    """The haplotype's index of the base past the ALT's run (the guard-masked base), and the flank
    after it, for `kind`."""
    *_, core, _, _, _, alt_run = SHAPES[kind]
    base = 120
    return base + alt_run, w.ref[base + len(core) :], w.ref[:base]


def _add(w, tag, hap, start, stop, n, low=None):
    """`n` reads of `hap[start:stop]`, with base quality 15 at haplotype index `low`."""
    seq = hap[start:stop]
    pos, cigar = _align(w.ref, seq, start)
    quals = [30] * len(seq)
    if low is not None and 0 <= low - start < len(seq):
        quals[low - start] = 15
    for k in range(n):
        w.reads.append(make_read(f"{tag}_{start}_{k}", seq, pos, cigar, quals=quals))


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("kind", ["delins", "insertion"])
def test_the_five_check_reads_ending_at_the_masked_base_stay_depth_only(tmp_path, kind, path):
    # one unit longer, ending exactly at the guard-masked base: no base past it to tell by
    w, row = _masked_past_run_world(tmp_path, kind, 0)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("kind", ["delins", "insertion"])
def test_a_read_showing_the_guards_change_at_the_masked_base_and_the_calls_base_past_it_counts(
    tmp_path, kind, path
):
    # T at the masked base, then the flank's own base past it: the call with the guard's change
    # there equal to T, not a longer run (a longer run shows the masked base's own A past it)
    w, row = _masked_past_run_world(tmp_path, kind, 1)
    p, right, left = _past_run(w, kind)
    *_, alt_run = SHAPES[kind]
    hap = left + "T" * (alt_run + 1) + right[1:]
    _add(w, "snv_t", hap, 90, p + 1 + 1 + 2, 6)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 27 + 6)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("kind", ["delins", "insertion"])
@pytest.mark.parametrize("ends", [2, 6])
def test_a_longer_run_read_that_reaches_past_the_masked_base_shows_the_longer_runs_base(
    tmp_path, kind, path, ends
):
    # one more T, read on past the masked base: the base there is the longer run's, not the call's
    w, row = _masked_past_run_world(tmp_path, kind, ends)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("kind", ["delins", "insertion"])
def test_a_read_showing_another_base_past_the_masked_base_stays_depth_only(tmp_path, kind, path):
    w, row = _masked_past_run_world(tmp_path, kind, 1)
    p, right, left = _past_run(w, kind)
    *_, alt_run = SHAPES[kind]
    other = next(b for b in "ACGT" if b not in (right[0], right[1], "T"))
    hap = left + "T" * (alt_run + 1) + other + right[2:]
    _add(w, "other", hap, 90, p + 1 + 1 + 2, 6)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("kind", ["delins", "insertion"])
def test_a_read_with_a_base_below_the_minimum_quality_past_the_masked_base_stays_depth_only(
    tmp_path, kind, path
):
    # the calls base past the masked base, read at Q15 (the minimum is 20): not read confidently
    w, row = _masked_past_run_world(tmp_path, kind, 1)
    p, right, left = _past_run(w, kind)
    *_, alt_run = SHAPES[kind]
    hap = left + "T" * (alt_run + 1) + right[1:]
    _add(w, "lowq", hap, 90, p + 1 + 1 + 2, 6, low=p + 1)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("kind", ["delins", "insertion"])
@pytest.mark.parametrize("ends", [1, 2])
def test_the_base_past_the_masked_base_is_found_on_the_alleles_own_bases(
    tmp_path, kind, path, ends
):
    # `_masked_past_run_world` with the right flank "AA" + flank: the call with the guard's change
    # T at the masked base reads T A C, one more T reads T A A, so the first base telling them
    # apart is two past the masked base, as the alleles' own bases (not the masked window) show.
    # A longer-run read ending one past the masked base does not reach it; one reaching it shows
    # the longer run's A there: depth only both (RJ-36)
    seed, last, right_seed, core, shift, ref_a, alt_a, alt_run = SHAPES[kind]
    left = _flank(120, seed, last=last)
    right = "AA" + _flank(120, right_seed, first="C")
    ref = left + core + right

    def haplotype(n, snv=False):
        return left + "T" * n + (("G" + right[1:]) if snv else right)

    base = len(left)
    starts = [base - 30, base - 15, base - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", haplotype(alt_run), starts, n=5)
    w.reads_of("snv", haplotype(alt_run, True), starts, n=4)
    tell = base + alt_run  # the guard-masked base past the ALT's run
    w.reads_of(
        "longer", haplotype(alt_run + 1), [base - 30], length=tell - (base - 30) + 1 + ends, n=6
    )
    (c,) = _counted(w, path, [(base + shift, ref_a, alt_a)])
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("ends", [0, 1])
def test_the_bases_that_run_a_run_on_are_found_on_the_allele_that_holds_the_run(
    tmp_path, path, ends
):
    # REF x[AC]TG, ALT x[GTT]TG: the run of 3 T is the ALT's alone. The guard masks the G past it
    # (12 ALT reads carry G>C there); 6 reads with one more T show T there, which runs the ALT's run
    # on, and end there (`ends` 0) or one base later, where the longer run's G is not the call's A:
    # depth only (RJ-36)
    left = _flank(120, 201, last="C")
    right = _flank(120, 202, first="A")
    ref = left + "ACTG" + right
    base = len(left)
    alt = left + "GTTTG" + right
    p = base + 4  # the G past the ALT's run
    starts = [base - 30, base - 15, base - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    w.reads_of("snv", alt[:p] + "C" + alt[p + 1 :], starts, n=4)
    longer = left + "GTTTTG" + right
    w.reads_of("longer", longer, [base - 30], length=p - (base - 30) + 1 + ends, n=6)
    (c,) = _counted(w, path, [(base, "AC", "GTT")])
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
def test_a_background_change_at_the_runs_last_base_keeps_the_run_next_rule(tmp_path, path):
    # `_masked_past_run_world("delins", 0)` with 6 more REF reads carrying T>C at the run's last T:
    # a germline change inside the run, masked on both windows. The run's next base is found on
    # the alleles' own bases, so the 6 longer-run reads ending at the guard-masked base stay depth
    # only (RJ-36)
    w, row = _masked_past_run_world(tmp_path, "delins", 0)
    bg = 120 + 9  # REF's last T of the run (CG at 120-121, T at 122-129)
    w.reads_of("ref_bg", w.ref[:bg] + "C" + w.ref[bg + 1 :], [120 - 30, 120 - 15, 120 - 4], n=2)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (18, 27)
    assert c.dp >= c.rd + c.ad + 6
