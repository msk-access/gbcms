"""The sequence judge holds the rules path's windows (RJ-36, the judge's half).

A REF or ALT call at a row with a window (a complex event with two flank bases, grown through the
runs it overlaps or touches; a short pure indel with RJ-27's repeat and a flank base) holds that
window on the called haplotype and on the best haplotype of every class that scores within the
margin of it; a read short of it is depth only. A call over a grown window whose base past the run
is below the minimum quality is depth only. SNVs have no window, nor MNVs: a read holding an
MNV's whole block counts by the block's bases alone (RJ-4). The shapes and the simulated
reads are those of `test_run_window_contract.py`, counted under `--read-judge sequence`.
"""

import logging

import pysam
import pytest
from helpers import count_checked, make_read, write_contig
from test_run_window_contract import (
    DEL1_8,
    FALSE6,
    LEFT6,
    POS6,
    POS8,
    REF6,
    REF8,
    RIGHT6,
    TRUTH8,
    _align,
    _flank,
    _invariants,
    _masked_past_run_world,
    _World,
    _world6,
    _world8,
)

from gbcms import _rs


class _JudgeWorld(_World):
    def count(self, rows, siblings=False, chrom="1"):
        fa = self.tmp_path / "w.fa"
        fa.write_text(f">{chrom}\n{self.ref}\n")
        pysam.faidx(str(fa))
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": len(self.ref)}]}
        raw, bam = self.tmp_path / "w.raw.bam", self.tmp_path / "w.bam"
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as out:
            for r in self.reads:
                out.write(r)
        pysam.sort("-o", str(bam), str(raw))
        pysam.index(str(bam))
        rows_in = [_rs.Variant(chrom, pos, r, a, "COMPLEX") for pos, r, a in rows]
        prepared = _rs.prepare_variants(rows_in, str(fa), 5, False, 1, True, read_judge="sequence")
        for pv in prepared:
            assert pv.gbcms_status == "PASS", pv.gbcms_status_reason
        counts = count_checked(
            str(bam),
            [pv.variant for pv in prepared],
            read_judge="sequence",
            reference_fasta=str(fa),
        )
        for c in counts:
            _invariants(c)
        return counts


def _judge_world(world_fn, tmp_path):
    w = world_fn(tmp_path)
    j = _JudgeWorld(tmp_path, w.ref)
    j.reads = w.reads
    return j


PATHS = ["rules", "sequence"]


def _counted(world, path, rows):
    """The counts of `rows` over `world`'s reads on `path`."""
    if path == "sequence":
        judged = _JudgeWorld(world.tmp_path, world.ref)
        judged.reads = world.reads
        world = judged
    assert isinstance(world, _World)
    return world.count(rows)


def test_a_read_ending_inside_the_run_is_depth_only_at_both_rows_under_the_judge(tmp_path):
    w = _judge_world(_world8, tmp_path)
    truth, del1 = w.count([(POS8, "C" + "T" * 6, "CTTTC"), (POS8, "C" + "T" * 7, "CTTTC")])
    # the 6 reads ending after 9 T fit the truth and the del+1 alike: depth only at both rows
    assert (truth.ad, truth.rd, truth.dp) == (15, 12, 12 + 15 + 21 + 6)
    assert (del1.ad, del1.rd, del1.dp) == (21, 12, 12 + 15 + 21 + 6)


def test_a_band_1_delins_read_short_of_its_flank_bases_is_depth_only_one_that_holds_them_counts(
    tmp_path,
):
    # a delins whose run is one base past it: the window is the change and two flank bases
    ref = _flank(300, 61)
    p = 150
    old = ref[p : p + 2]
    new = next(b for b in "ACGT" if b not in (old + ref[p - 1] + ref[p + 2]))
    alt = ref[:p] + new + ref[p + 2 :]
    w = _JudgeWorld(tmp_path, ref)
    w.reads_of("ref", ref, [p - 30, p - 12], length=40, n=3)
    w.reads_of("alt", alt, [p - 30, p - 12], length=40, n=4)
    # ends one base after the change: the two flank bases cover a single base past it
    w.reads_of("short", alt, [p - 30], length=30 + 1 + 1, n=5)
    (row,) = w.count([(p, old, new)])
    assert (row.ad, row.rd) == (8, 6)
    assert row.dp >= 6 + 8


def test_a_masked_base_past_a_grown_run_is_depth_only_under_the_judge(tmp_path):
    w = _JudgeWorld(tmp_path, REF6)
    ev = POS6
    starts = [ev - 30, ev - 15]
    past = len(REF6[:POS6]) + 18  # the base past the 12 A, as the reference numbers it
    w.reads_of("ref", REF6, starts, n=4)
    w.reads_of("ref_lowq", REF6, starts, n=2, low=past)
    w.reads_of("false", FALSE6, starts, n=5)
    w.reads_of("false_lowq", FALSE6, starts, n=3, low=past - 3)
    (row,) = w.count([(POS6, "AAAAACA", "GGGA")])
    # the reads whose base past the run is masked are depth only
    assert (row.ad, row.rd) == (10, 8)
    assert row.dp >= 8 + 10


def test_reads_holding_the_windows_still_count_under_the_judge(tmp_path):
    w = _judge_world(_world6, tmp_path)
    (row,) = w.count([(POS6, "AAAAACA", "GGGA")])
    # the false allele's own reads hold the window and are ALT; the truth's 13 A are not
    assert row.ad == 15
    assert row.rd == 12
    assert row.dp >= 12 + 15


def test_an_unlisted_truths_reads_ending_inside_the_run_are_no_alt_at_the_del_plus_one_row(
    tmp_path,
):
    # the 8:120818709 shape with the truth nobody listed: its 6 reads ending after 9 T fit the
    # del+1 row's ALT as well as the truth, which is no candidate here; they hold no window
    ev = POS8
    w = _JudgeWorld(tmp_path, REF8)
    w.reads_of("ref", REF8, [ev - 20, ev - 10, ev - 2], n=4)
    w.reads_of("false", DEL1_8, [ev - 20, ev - 10, ev - 2], n=7)
    w.reads_of("short", TRUTH8, [ev - 30], length=30 + 5 + 9, n=6)
    (row,) = w.count([(POS8, "C" + "T" * 7, "CTTTC")])
    assert (row.ad, row.rd) == (21, 12)
    assert row.dp >= 12 + 21 + 6


def test_a_padded_snv_has_no_window_under_the_judge(tmp_path):
    # GTGT>GTTT keeps its padding and substitutes one base: an SNV, so a read that holds the
    # changed base counts although it ends before the two flank bases a window would need
    ref = _flank(300, 61)
    p = 150
    old = ref[p : p + 4]
    new = old[:2] + next(b for b in "ACGT" if b != old[2]) + old[3]
    alt = ref[:p] + new + ref[p + 4 :]
    w = _JudgeWorld(tmp_path, ref)
    w.reads_of("ref", ref, [p - 30, p - 12], length=40, n=3)
    w.reads_of("alt", alt, [p - 30, p - 12], length=40, n=4)
    # ends on the last padding base: no flank base past the block
    w.reads_of("short_alt", alt, [p - 30], length=30 + 4, n=5)
    w.reads_of("short_ref", ref, [p - 30], length=30 + 4, n=2)
    (row,) = w.count([(p, old, new)])
    assert (row.ad, row.rd) == (8 + 5, 6 + 2)
    assert row.dp >= row.ad + row.rd


@pytest.mark.parametrize("ends", [0, 1])
@pytest.mark.parametrize("kind", ["delins", "insertion"])
def test_a_longer_run_ending_at_or_past_a_guard_masked_base_is_no_alt_under_the_judge(
    tmp_path, kind, ends
):
    base, row = _masked_past_run_world(tmp_path, kind, ends)
    w = _JudgeWorld(tmp_path, base.ref)
    w.reads = base.reads
    (c,) = w.count([row])
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6


@pytest.mark.parametrize("path", PATHS)
def test_a_masked_base_past_a_grown_run_at_the_reads_end_is_depth_only(tmp_path, path):
    # the shape of test_a_masked_base_past_a_grown_run_is_depth_only_under_the_judge, with 6 more
    # ALT reads that end at the window's last base (the A after the C past the run) and read that C
    # and that A at Q10: the base past the run is not read confidently, though the judge's alignment
    # leaves the two masked bases out at the read's end: depth only in both paths (RJ-36)
    w = _World(tmp_path, REF6)
    ev = POS6
    starts = [ev - 30, ev - 15]
    past = POS6 + 18  # the base past the 12 A, as the reference numbers it
    w.reads_of("ref", REF6, starts, n=4)
    w.reads_of("ref_lowq", REF6, starts, n=2, low=past)
    w.reads_of("false", FALSE6, starts, n=5)
    w.reads_of("false_lowq", FALSE6, starts, n=3, low=past - 3)
    last = past - 3 + 1  # the window's last base on the ALT's haplotype
    for s in starts:
        seq = FALSE6[s : last + 1]
        pos, cigar = _align(REF6, seq, s)
        quals = [30] * (len(seq) - 2) + [10, 10]
        for k in range(3):
            w.reads.append(make_read(f"end_lowq_{s}_{k}", seq, pos, cigar, quals=quals))
    (row,) = _counted(w, path, [(POS6, "AAAAACA", "GGGA")])
    assert (row.ad, row.rd) == (10, 8)
    assert row.dp == 8 + 4 + 10 + 6 + 6


@pytest.mark.parametrize("path", PATHS)
def test_reads_short_of_the_window_that_tie_two_listed_alleles_are_no_partial_evidence(
    tmp_path, path
):
    # the 8:120818709 shape, both rows listed: the 6 reads ending after 9 T tie the truth and the
    # del+1 row; they hold no window, so they are depth only in both paths, not partial evidence
    # (RJ-36 (3)): partial_alt is the other run length's reads alone
    w = _world8(tmp_path)
    truth, del1 = _counted(
        w, path, [(POS8, "C" + "T" * 6, "CTTTC"), (POS8, "C" + "T" * 7, "CTTTC")]
    )
    assert (truth.ad, truth.rd, truth.partial_alt) == (15, 12, 21)
    assert (del1.ad, del1.rd, del1.partial_alt) == (21, 12, 15)


# two listed delins at one POS with one ALT, REF one base longer in the second, and no run on any
# allele: their haplotypes agree through the ALT's GT and differ at the base past it
LEFT_T = _flank(120, 301, last="A")
MID_T = _flank(12, 427)
RIGHT_T = _flank(120, 303)
REF_T = LEFT_T + MID_T + RIGHT_T
POS_T = len(LEFT_T)
X_T, Y_T = (POS_T, MID_T[:3], "GT"), (POS_T, MID_T[:4], "GT")


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("past", [-1, 0, 1])
def test_a_read_short_of_the_window_at_a_complex_site_with_no_run_is_no_partial_evidence(
    tmp_path, path, past
):
    # 6 reads of the first row's haplotype ending `past` bases after the GT (-1: on its G), short of
    # both rows' windows: at -1 and 0 they tie the two rows, at 1 they show the first row's base
    # there. A read short of a complex site's window is depth only at both rows, no partial evidence,
    # also where no run lies (RJ-36 (3)): partial_alt is the other row's reads alone
    hx = LEFT_T + "GT" + MID_T[3:] + RIGHT_T
    hy = LEFT_T + "GT" + MID_T[4:] + RIGHT_T
    starts = [POS_T - 30, POS_T - 15, POS_T - 4]
    w = _World(tmp_path, REF_T)
    w.reads_of("ref", REF_T, starts, n=4)
    w.reads_of("x", hx, starts, n=5)
    w.reads_of("y", hy, starts, n=7)
    w.reads_of("short", hx, [POS_T - 30], length=30 + 2 + past, n=6)
    x, y = _counted(w, path, [X_T, Y_T])
    assert (x.ad, x.rd, x.partial_alt) == (15, 12, 21)
    assert (y.ad, y.rd, y.partial_alt) == (21, 12, 15)
    assert x.dp == y.dp == 12 + 15 + 21 + 6


# the two shapes of 6:108243120 with the longer allele 3 bases longer than the shorter: the reference
# (REF's haplotype), the ALT's haplotype and the row
LONGER6 = {
    "alt_longer": (FALSE6, REF6, (POS6, "GGGA", "AAAAACA")),
    "ref_longer": (REF6, FALSE6, (POS6, "AAAAACA", "GGGA")),
}


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("shape", sorted(LONGER6))
def test_a_longer_alleles_read_ending_short_of_its_own_base_past_the_run_is_depth_only(
    tmp_path, path, shape
):
    # the longer allele's 12 A end at POS+17 and the base past them is POS+18; the shorter allele's
    # window (19 bases) ends at POS+16. The longer allele's run starts inside the bases both windows
    # hold, so its reads ending at POS+16 or POS+17 end inside the run and fit it and it with
    # another run length alike: each allele holds its own window to its own base past the run, so
    # they are depth only (RJ-36)
    ref, alt, row = LONGER6[shape]
    ev = POS6
    starts = [ev - 30, ev - 15, ev - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    w.reads_of("short16", REF6, [ev - 30], length=47, n=3)
    w.reads_of("short17", REF6, [ev - 30], length=48, n=3)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 15)
    assert c.dp >= 12 + 15 + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("masked_at", [10, 16, 17])
def test_a_guard_mask_inside_the_longer_run_leaves_the_short_reads_depth_only(
    tmp_path, path, masked_at
):
    # the test above with 6 REF reads and 6 ALT reads that carry A>G at one of the longer allele's
    # 12 A (REF's POS+masked_at, the ALT's 3 bases before it): the guard masks that base on both
    # windows. A mask weighs on the reads alone (RJ-23), and the run is the allele's own bases: the
    # reads ending at POS+16 or POS+17 still end inside it, and are depth only (RJ-36)
    ref, alt, row = LONGER6["ref_longer"]
    ev = POS6
    starts = [ev - 30, ev - 15, ev - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    at = ev + masked_at
    w.reads_of("ref_bg", ref[:at] + "G" + ref[at + 1 :], starts, n=2)
    w.reads_of("alt_bg", alt[: at - 3] + "G" + alt[at - 2 :], starts, n=2)
    w.reads_of("short16", REF6, [ev - 30], length=47, n=3)
    w.reads_of("short17", REF6, [ev - 30], length=48, n=3)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12 + 6, 15 + 6)
    assert c.dp == 18 + 21 + 6


# the longer allele's reads ending inside the length difference, outside any run: `norun` is
# AAAAAC>GGG (and back) before 12 bases with no run, the shorter allele's window ending at POS+4,
# the reads at POS+4 and POS+5; `run_past` is a 20>1 delins before GG, the shorter allele's window
# ending at POS+4 and the longer allele's run starting at POS+20, the reads at POS+8 and POS+15
NORUN = _flank(12, 500)
LEFT_P = _flank(120, 602, last="A")
CORE_P = _flank(20, 610)
RIGHT_P = _flank(120, 1610, first="T")
OUTSIDE = {
    "norun_ref_longer": (
        LEFT6 + "AAAAAC" + NORUN + RIGHT6,
        LEFT6 + "GGG" + NORUN + RIGHT6,
        (POS6, "AAAAAC", "GGG"),
        (4, 5),
    ),
    "norun_alt_longer": (
        LEFT6 + "GGG" + NORUN + RIGHT6,
        LEFT6 + "AAAAAC" + NORUN + RIGHT6,
        (POS6, "GGG", "AAAAAC"),
        (4, 5),
    ),
    "run_past_ref_longer": (
        LEFT_P + CORE_P + "GG" + RIGHT_P,
        LEFT_P + "C" + "GG" + RIGHT_P,
        (len(LEFT_P), CORE_P, "C"),
        (8, 15),
    ),
}


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("shape", sorted(OUTSIDE))
def test_a_longer_alleles_read_ending_outside_a_run_still_counts(tmp_path, path, shape):
    # the control of the test above: a read of the longer allele that holds the bases both windows
    # hold and ends inside the length difference outside a run shows bases the other allele lacks,
    # and counts for its allele, as RJ-23 counts it: at a site with no run, and where the longer
    # allele's run starts past the read's end (RJ-36)
    ref, alt, row, ends = OUTSIDE[shape]
    longer = ref if len(row[1]) > len(row[2]) else alt
    ev = row[0]
    starts = [ev - 30, ev - 15, ev - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    for e in ends:
        w.reads_of(f"longer{e}", longer, [ev - 30], length=30 + e + 1, n=3)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == ((12 + 6, 15) if longer == ref else (12, 15 + 6))
    assert c.dp == 12 + 15 + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("length", [38, 42, 44, 46])
def test_a_read_short_of_a_grown_window_with_an_indel_in_its_alignment_is_depth_only(
    tmp_path, path, length
):
    # GGGA>AAAAACA over a reference with GGG before 12 A: ALT reads ending inside the ALT's run,
    # aligned with the 3 bases the ALT adds as an insertion, hold no window. They fit the ALT and
    # the ALT with another run length alike: depth only in both paths, no partial evidence (RJ-36)
    ref, alt, row = LONGER6["alt_longer"]
    ev = POS6
    starts = [ev - 30, ev - 15, ev - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    w.reads_of("short", alt, [ev - 30], length=length, n=6)
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 0)
    assert c.dp == 12 + 15 + 6


# an MNV before a run: GA>CG before 8 T
LEFT_M = _flank(120, 81, last="A")
RIGHT_M = _flank(120, 82, first="C")
REF_M = LEFT_M + "GA" + "T" * 8 + RIGHT_M
ALT_M = LEFT_M + "CG" + "T" * 8 + RIGHT_M
POS_M = len(LEFT_M)


def _mnv_world(tmp_path):
    w = _World(tmp_path, REF_M)
    w.reads_of("ref", REF_M, [POS_M - 30, POS_M - 15, POS_M - 4], n=4)
    w.reads_of("alt", ALT_M, [POS_M - 30, POS_M - 15, POS_M - 4], n=5)
    return w


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("length", [36, 70])
def test_an_mnv_read_whose_bases_are_the_alt_unshifted_is_alt_whatever_its_cigar(
    tmp_path, path, length
):
    # reads with the ALT's own bases (CG and the T after it), written with the block shifted (an
    # insertion before it, a deletion after): their bases, read without the alignment's gaps, are
    # the ALT's and no other run length's, so they are judged as a plain MNP read is, by bases:
    # ALT in both paths, ending inside the run (36 bases) or past it (70)
    w = _mnv_world(tmp_path)
    s = POS_M - 30
    cigar = ((0, 30), (1, 1), (0, 1), (2, 1), (0, length - 32))
    for k in range(6):
        w.reads.append(make_read(f"shifted_{k}", ALT_M[s : s + length], s, cigar))
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad) == (12, 21)
    assert c.dp >= c.rd + c.ad


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("run", [7, 9])
def test_an_mnv_read_with_another_run_length_read_past_the_run_is_another_allele_in_both_paths(
    tmp_path, path, run
):
    # reads with the MNV's CG and one T fewer or more, read past the run: their gaps change the
    # run's length and a confident base past the run tells them from REF and the ALT, so they are
    # another allele in both paths, partial evidence (RJ-36, RJ-9; decided)
    w = _mnv_world(tmp_path)
    other = LEFT_M + "CG" + "T" * run + RIGHT_M
    w.reads_of("other", other, [POS_M - 30], n=6)
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6)
    assert c.dp == 12 + 15 + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("run,end", [(7, 9), (7, 10), (9, 10)])
def test_an_mnv_read_with_another_run_length_ending_near_its_run_end_is_another_allele(
    tmp_path, path, run, end
):
    # reads with the MNV's CG and one T fewer or more that end at POS+end, one base past their run
    # or at the base where the ALT's run ends: their gaps change the run's length and the last base
    # tells them from REF and the ALT, so they are another allele in both paths (RJ-36, RJ-9;
    # decided)
    w = _mnv_world(tmp_path)
    other = LEFT_M + "CG" + "T" * run + RIGHT_M
    w.reads_of("short", other, [POS_M - 30], length=30 + end + 1, n=6)
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6)
    assert c.dp == 12 + 15 + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("run", [7, 9])
def test_an_mnv_read_of_the_ref_block_with_another_run_length_is_another_allele_in_both_paths(
    tmp_path, path, run
):
    # reads with REF's GA and one T fewer or more, read past the run: their gaps change the run's
    # length, so they are another allele in both paths, not REF, whatever the aligner writes for
    # the run length (a deletion or an insertion beside the block; RJ-36, RJ-9; decided)
    w = _mnv_world(tmp_path)
    other = LEFT_M + "GA" + "T" * run + RIGHT_M
    w.reads_of("other", other, [POS_M - 30], length=60, n=6)
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6)
    assert c.dp == 12 + 15 + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("shape", ["GA>CG", "AGG>CCC"])
def test_an_mnv_read_with_another_run_length_and_a_low_quality_base_past_its_run_is_another_allele(
    tmp_path, path, shape
):
    # reads with the ALT block and one T fewer, read past the run, with the base past their run
    # below the minimum quality: a confident base after it still tells them from REF and the ALT,
    # so they are another allele in both paths (RJ-36, RJ-9; decided)
    if shape == "GA>CG":
        left, right, ref_al, alt_al, run = LEFT_M, RIGHT_M, "GA", "CG", 8
    else:
        left, right, ref_al, alt_al, run = LEFT_C, RIGHT_C, "AGG", "CCC", 6
    p = len(left)
    ref = left + ref_al + "T" * run + right
    alt = left + alt_al + "T" * run + right
    starts = [p - 30, p - 15, p - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    fewer = left + alt_al + "T" * (run - 1) + right
    w.reads_of("low", fewer, [p - 30], length=60, n=6, low=p + len(alt_al) + run - 1)
    (c,) = _counted(w, path, [(p, ref_al, alt_al)])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6)
    assert c.dp == 12 + 15 + 6


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("run", [7, 9])
@pytest.mark.parametrize("length,partial", [(60, 6), (42, 0)])
def test_an_mnv_read_with_another_run_length_is_told_by_its_first_confident_base_past_the_run(
    tmp_path, path, run, length, partial
):
    # reads with the MNV's CG and one T fewer or more whose bases from the end of the shorter of
    # their run and the ALT's to 2 bases past the ALT's run are below the minimum quality: there
    # they fit the ALT as it is and the ALT with their run length alike. Read on, the first
    # confident base where the two differ tells them: another allele in both paths (60 bases). A
    # read that ends at those bases has no such base and fits both alike: depth only (42 bases;
    # RJ-36, RJ-9; decided)
    w = _mnv_world(tmp_path)
    other = LEFT_M + "CG" + "T" * run + RIGHT_M
    s = POS_M - 30
    seq = other[s : s + length]
    pos, cigar = _align(REF_M, seq, s)
    quals = [30] * len(seq)
    for j in range(min(run, 8), 10):
        quals[POS_M + 2 + j - s] = 2
    for k in range(6):
        w.reads.append(make_read(f"lowq_{k}", seq, pos, cigar, quals=quals))
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, partial)
    assert c.dp == 12 + 15 + 6
    _invariants(c)


# an MNV after a run: GA>CG after A and 8 T
LEFT_L = _flank(120, 91, last="A")
RIGHT_L = _flank(120, 92, first="C")
REF_L = LEFT_L + "T" * 8 + "GA" + RIGHT_L
ALT_L = LEFT_L + "T" * 8 + "CG" + RIGHT_L
POS_L = len(LEFT_L) + 8


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("run", [7, 9])
@pytest.mark.parametrize("whole,partial", [(True, 6), (False, 0)])
def test_an_mnv_read_with_another_run_length_before_the_block_is_told_by_its_first_confident_base(
    tmp_path, path, run, whole, partial
):
    # as above, the run before the block, read leftward from it: reads with the ALT block and one T
    # fewer or more whose bases from the end of the shorter of their run and the ALT's to 2 bases
    # past the ALT's run are below the minimum quality. From 30 bases into the left flank, the first
    # confident base past them tells them: another allele in both paths. A read that starts at those
    # bases has no such base: depth only (RJ-36, RJ-9; decided)
    starts = [POS_L - 30, POS_L - 20, POS_L - 12]
    w = _World(tmp_path, REF_L)
    w.reads_of("ref", REF_L, starts, n=4)
    w.reads_of("alt", ALT_L, starts, n=5)
    other = LEFT_L + "T" * run + "CG" + RIGHT_L
    block = len(LEFT_L) + run
    s = len(LEFT_L) - 30 if whole else block - 10
    seq = other[s : block + 30]
    pos, cigar = _align(REF_L, seq, s)
    quals = [30] * len(seq)
    for j in range(min(run, 8), 10):
        quals[block - 1 - j - s] = 2
    for k in range(6):
        w.reads.append(make_read(f"lowq_{k}", seq, pos, cigar, quals=quals))
    (c,) = _counted(w, path, [(POS_L, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, partial)
    assert c.dp == 12 + 15 + 6
    _invariants(c)


# an MNV before a run, its right flank CAGTG: GA>CG before 8 T
RIGHT_D = "CAGTG" + _flank(115, 93, first="A")
REF_D = LEFT_M + "GA" + "T" * 8 + RIGHT_D
ALT_D = LEFT_M + "CG" + "T" * 8 + RIGHT_D


@pytest.mark.parametrize("path", PATHS)
def test_an_mnv_read_is_read_on_only_to_its_next_gap_past_the_run(tmp_path, path):
    # reads with the ALT block, one T fewer, and the flank's T deleted 3 bases past their run (CAG,
    # then G), whose bases from the ALT's run end to 2 past it are below the minimum quality. Past
    # the second deletion their bases are shifted against the reference, and the first (G) fits
    # the ALT as it is by chance (CAGTG). Read only up to that deletion, no base tells them: depth
    # only, not ALT (RJ-36)
    starts = [POS_M - 30, POS_M - 15, POS_M - 4]
    w = _World(tmp_path, REF_D)
    w.reads_of("ref", REF_D, starts, n=4)
    w.reads_of("alt", ALT_D, starts, n=5)
    s = POS_M - 30
    seq = (LEFT_M + "CG" + "T" * 7 + "CAG" + RIGHT_D[4:])[s : s + 70]
    cigar = ((0, 30 + 2 + 7), (2, 1), (0, 3), (2, 1), (0, 70 - 30 - 2 - 7 - 3))
    quals = [30] * len(seq)
    for j in range(7, 10):
        quals[30 + 2 + j] = 2
    for k in range(6):
        w.reads.append(make_read(f"gap_{k}", seq, s, cigar, quals=quals))
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 0)
    assert c.dp == 12 + 15 + 6
    _invariants(c)


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize(
    "start,cigar",
    [(-1, ((0, 1), (1, 1), (0, 1), (2, 1), (0, 57))), (0, ((1, 1), (0, 1), (2, 1), (0, 58)))],
)
def test_an_mnv_read_starting_in_the_left_flank_with_an_indel_at_the_block_is_alt(
    tmp_path, path, start, cigar
):
    # reads with the ALT's own bases that start one base into the left flank, or at the block,
    # written with the block shifted (an insertion before it, a deletion after): read by their
    # bases they are a plain MNP read, ALT in both paths, as one written without the indel is
    # (RJ-36, judged by bases)
    w = _mnv_world(tmp_path)
    s = POS_M + start
    for k in range(6):
        w.reads.append(make_read(f"inside_{k}", ALT_M[s : s + 60], s, cigar))
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 21, 0)
    assert c.dp == 12 + 21


# an MNV before a run, a third base past it: AGG>CCC before 6 T, then AAGGAA
LEFT_C = _flank(120, 83, last="G")
RIGHT_C = "AAGGAA" + _flank(120, 84, first="C")
POS_C = len(LEFT_C)


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("run", [5, 7])
def test_an_mnv_read_with_another_run_length_past_the_window_is_another_allele_whatever_the_aligner_wrote(
    tmp_path, path, run
):
    # reads with the MNV's CCC and one T fewer or more, read past the run and the windows: their
    # gaps change the run's length, so they are another allele in both paths (RJ-36, RJ-9;
    # decided), however the aligner writes the length difference (here at the block)
    ref = LEFT_C + "AGG" + "T" * 6 + RIGHT_C
    alt = LEFT_C + "CCC" + "T" * 6 + RIGHT_C
    starts = [POS_C - 30, POS_C - 15, POS_C - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    other = LEFT_C + "CCC" + "T" * run + RIGHT_C
    w.reads_of("other", other, [POS_C - 30], length=60, n=6)
    (c,) = _counted(w, path, [(POS_C, "AGG", "CCC")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6)
    assert c.dp == 12 + 15 + 6


# an MNV whose REF block ends in the run beside it: GCC>CAG after GCGC, before 8 C then G
LEFT_K = _flank(120, 87, last="T") + "GCGC"
RIGHT_K = "G" + _flank(120, 88, first="A")
POS_K = len(LEFT_K)
REF_K = LEFT_K + "GCC" + "C" * 8 + RIGHT_K
ALT_K = LEFT_K + "CAG" + "C" * 8 + RIGHT_K


@pytest.mark.parametrize("path", PATHS)
def test_an_mnv_read_whose_gaps_change_a_run_it_ends_inside_is_depth_only(tmp_path, path):
    # 6 ALT reads that end 4 C into the run, written by the aligner with two insertions at the
    # block: their gaps would make the C run longer, and they end inside it, so no base they read
    # tells them from the ALT with that run, depth only (RJ-36). 6 reads with the ALT block and one C
    # fewer read past the run: another allele (RJ-36, RJ-9; decided). The 5 ALT reads from POS-4
    # start at the GC run's first base and are written with two bases inserted past the block: by
    # their bases the ALT, or the ALT with one GC more before the block, depth only too. In both paths
    starts = [POS_K - 30, POS_K - 15, POS_K - 4]
    w = _World(tmp_path, REF_K)
    w.reads_of("ref", REF_K, starts, n=4)
    w.reads_of("alt", ALT_K, starts, n=5)
    w.reads_of("inrun", ALT_K, [POS_K - 30], length=30 + 3 + 4, n=6)
    fewer = LEFT_K + "CAG" + "C" * 7 + RIGHT_K
    w.reads_of("fewer", fewer, [POS_K - 30], length=60, n=6)
    assert any(len(r.cigartuples) > 1 for r in w.reads if r.query_name.startswith("inrun"))
    assert any(len(r.cigartuples) > 1 for r in w.reads if r.query_name.startswith("fewer"))
    assert any(
        len(r.cigartuples) > 1 for r in w.reads if r.query_name.startswith(f"alt_{POS_K - 4}")
    )
    (c,) = _counted(w, path, [(POS_K, "GCC", "CAG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 10, 6)
    assert c.dp == 12 + 10 + 6 + 6 + 5


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("run,start", [(9, 30), (9, 8), (7, 30), (7, 8)])
def test_an_mnv_read_with_another_run_length_written_with_its_gap_off_the_block_is_another_allele(
    tmp_path, path, run, start
):
    # 6 reads with the ALT block CAG and one C more or fewer, from 30 or 8 bases before the block:
    # the aligner writes one C more as an insertion a base before the block (so the block where the
    # alignment places it reads another allele), and one fewer as a deletion at the block. Each
    # reads past the run, and its one gap is the run's change of length, so it is another allele in
    # both paths (RJ-36, RJ-9; decided). The 5 ALT reads from POS-4 are depth only, as above
    starts = [POS_K - 30, POS_K - 15, POS_K - 4]
    w = _World(tmp_path, REF_K)
    w.reads_of("ref", REF_K, starts, n=4)
    w.reads_of("alt", ALT_K, starts, n=5)
    other = LEFT_K + "CAG" + "C" * run + RIGHT_K
    w.reads_of("other", other, [POS_K - start], length=60, n=6)
    (c,) = _counted(w, path, [(POS_K, "GCC", "CAG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 10, 6)
    assert c.dp == 12 + 10 + 6 + 5
    assert c.dpf >= c.rdf + c.adf
    assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize(
    "block,run,low",
    [("GA", 7, 0), ("GA", 9, 0), ("GA", 9, 1), ("CG", 7, 0), ("CG", 9, 0), ("CG", 9, 1)],
)
def test_an_mnv_read_with_another_run_length_and_a_masked_block_base_is_another_allele(
    tmp_path, path, block, run, low
):
    # 6 reads with REF's or the ALT's block and one T fewer or more, one block base masked (below
    # the minimum quality), read past the run: the block's other base places them on the block, and
    # their gaps change the run's length, so they are another allele in both paths, REF's block or
    # the ALT's (RJ-36, RJ-9; decided)
    w = _mnv_world(tmp_path)
    other = LEFT_M + block + "T" * run + RIGHT_M
    w.reads_of("masked", other, [POS_M - 30], length=60, n=6, low=POS_M + low)
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6)
    assert c.dp == 12 + 15 + 6
    assert c.dpf >= c.rdf + c.adf
    assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev


# a padded MNV after a run: AA>AT after GTTT, before TAAC. The ALT with one T fewer (GTTT AT AAC)
# has the bases of REF with one A fewer
LEFT_Q = _flank(120, 95, last="C") + "AAGTTT"
RIGHT_Q = "TAACTAGC" + _flank(120, 96, first="G")
POS_Q = len(LEFT_Q)


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("start", [12, 30])
@pytest.mark.parametrize("masked", [False, True])
def test_an_mnv_read_placed_on_its_block_only_through_a_masked_base_gets_no_call_from_it(
    tmp_path, path, start, masked
):
    # 6 reads of the ALT with one T fewer: placed from the right, the read's T before the AA falls
    # on the block's shared A, so REF fits only where that T is masked (below the minimum
    # quality). A base REF and the ALT share places the read and must be confident (one quality
    # contract): the read gets no call from the block, masked or not
    ref = LEFT_Q + "AA" + RIGHT_Q
    alt = LEFT_Q + "AT" + RIGHT_Q
    shorter = LEFT_Q + "AT" + RIGHT_Q[1:]
    starts = [POS_Q - 30, POS_Q - 15, POS_Q - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", alt, starts, n=5)
    low = POS_Q - 1 if masked else None
    w.reads_of("shorter", shorter, [POS_Q - start], length=52, n=6, low=low)
    (c,) = _counted(w, path, [(POS_Q, "AA", "AT")])
    assert (c.rd, c.ad) == (12, 15)
    assert c.dp == 12 + 15 + 6
    assert c.dpf >= c.rdf + c.adf
    assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev


@pytest.mark.parametrize("path", PATHS)
def test_an_mnv_read_with_another_run_length_goes_to_the_listed_row_it_spells(tmp_path, path):
    # the 7 T reads past the windows spell a listed row exactly (GAT>CG: the CG and the shorter
    # run): the multi-allelic rules give them to that row, not to the MNV's ALT
    w = _mnv_world(tmp_path)
    other = LEFT_M + "CG" + "T" * 7 + RIGHT_M
    w.reads_of("other", other, [POS_M - 30], n=6)
    rows = [(POS_M, "GA", "CG"), (POS_M, "GAT", "CG")]
    if path == "sequence":
        judged = _JudgeWorld(w.tmp_path, w.ref)
        judged.reads = w.reads
        mnv, delins = judged.count(rows)
    else:
        mnv, delins = w.count(rows, siblings=True)
    assert (mnv.rd, mnv.ad) == (12, 15)
    assert delins.ad == 6


# a padded MNV whose ALT block ends in a run: ATGT>ATTT before TTC, as at a false partner of an
# insertion of T (the truth ATG>ATTT, one T more: 6 T where the MNV's ALT has 5)
LEFT_W = _flank(120, 97, last="G")
RIGHT_W = _flank(120, 98, first="A")
POS_W = len(LEFT_W)
REF_W = LEFT_W + "ATGTTTC" + RIGHT_W
ALT_W = LEFT_W + "ATTTTTC" + RIGHT_W
TRUTH_W = LEFT_W + "A" + "T" * 6 + "C" + RIGHT_W


def _partner_world(tmp_path):
    """REF and ALT reads of ATGT>ATTT, and 6 reads of the truth with one T more, 3 written with the
    inserted T at the block and 3 with it a base past the block."""
    starts = [POS_W - 30, POS_W - 15, POS_W - 4]
    w = _World(tmp_path, REF_W)
    w.reads_of("ref", REF_W, starts, n=4)
    w.reads_of("alt", ALT_W, starts, n=5)
    s = POS_W - 30
    seq = TRUTH_W[s : s + 60]
    for k, at in enumerate([2, 2, 2, 5, 5, 5]):
        # the inserted T before REF's base POS+at: inside the block (POS+2), or past it (POS+5)
        cigar = ((0, 30 + at), (1, 1), (0, 60 - 31 - at))
        w.reads.append(make_read(f"truth_{at}_{k}", seq, s, cigar))
    return w


@pytest.mark.parametrize("path", PATHS)
def test_an_mnv_read_with_its_run_one_unit_longer_is_another_allele_where_the_truth_is_not_listed(
    tmp_path, path
):
    # the 6 truth reads carry the ALT's block and one T more past it, read past the run: their gap
    # changes the run's length, so at the MNV's row they are another allele in both paths, neither
    # REF nor ALT, with the inserted T at the block or past it (RJ-36, RJ-9; decided)
    w = _partner_world(tmp_path)
    (c,) = _counted(w, path, [(POS_W, "ATGT", "ATTT")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6)
    assert c.dp == 12 + 15 + 6
    assert c.dpf >= c.rdf + c.adf
    assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev


@pytest.mark.parametrize("path", PATHS)
def test_an_mnv_read_with_its_run_one_unit_longer_goes_to_the_listed_truth(tmp_path, path):
    # the truth ATG>ATTT listed as a second row: the 6 truth reads spell it, so they count ALT for
    # it, and at the MNV's row they are neither REF nor ALT, in both paths
    w = _partner_world(tmp_path)
    rows = [(POS_W, "ATGT", "ATTT"), (POS_W, "ATG", "ATTT")]
    if path == "sequence":
        judged = _JudgeWorld(w.tmp_path, w.ref)
        judged.reads = w.reads
        mnv, truth = judged.count(rows)
    else:
        mnv, truth = w.count(rows, siblings=True)
    assert (mnv.rd, mnv.ad) == (12, 15)
    assert truth.ad == 6
    for c in (mnv, truth):
        assert c.dp >= c.rd + c.ad
        assert c.dpf >= c.rdf + c.adf
        assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("end", [1, 2, 3, 4])
def test_an_n_in_the_reference_is_no_run_base(tmp_path, path, end):
    # C>GT before NN: a run is of A, C, G or T, so no window grows through the NN (RJ-36), and
    # every ALT read holding the change and its two flank bases counts, as on develop
    left = _flank(120, 91, last="A")
    right = _flank(120, 92, first="G")
    ref = left + "C" + "NN" + right
    p = len(left)
    starts = [p - 30, p - 15, p - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", left + "C" + "AC" + right, starts, n=4)
    alt = left + "GT" + "AC" + right
    w.reads_of("alt", alt, starts, n=5)
    w.reads_of("short", alt, [p - 30], length=30 + 2 + end, n=6)
    (c,) = _counted(w, path, [(p, "C", "GT")])
    assert (c.rd, c.ad) == (12, 21)


def _contig_end_world(tmp_path, tail):
    """AAAAAC>GGG before 12 A that end `tail` bases before the contig's end; the base reads run to
    the end, and 6 ALT reads end 4 A into the run."""
    ref = LEFT6 + "AAAAAC" + "A" * 12 + tail
    alt = LEFT6 + "GGG" + "A" * 12 + tail
    ev = POS6
    w = _World(tmp_path, ref)
    for s in (ev - 30, ev - 15, ev - 4):
        w.reads_of("ref", ref, [s], length=len(ref) - s, n=4)
        w.reads_of("alt", alt, [s], length=len(alt) - s, n=5)
    w.reads_of("short", alt, [ev - 30], length=30 + 3 + 4, n=6)
    return w, (ev, "AAAAAC", "GGG")


@pytest.mark.parametrize("path", PATHS)
def test_a_run_one_base_before_the_contig_end_is_held_to_that_base(tmp_path, path):
    # the contig ends one base past the run: that base is the base past it, and the windows hold it
    # (one flank base on that side): the reads ending inside the run are depth only (RJ-36)
    w, row = _contig_end_world(tmp_path, "C")
    (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 15)
    assert c.dp == 12 + 15 + 6


@pytest.mark.parametrize("path", PATHS)
def test_a_run_ending_the_contig_falls_back_alike_in_both_paths(tmp_path, path, caplog):
    # the run ends the contig: no base past it tells its length. Both paths count the row by the
    # previous complex classifier, and say so once
    w, row = _contig_end_world(tmp_path, "")
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        _rs.reset_log_caching()
        (c,) = _counted(w, path, [row])
    assert (c.rd, c.ad) == (12, 21)
    said = [r.getMessage() for r in caplog.records if "could not be judged" in r.getMessage()]
    assert said and all("classified by the previous complex classifier" in m for m in said)


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("tail", ["", "C"])
def test_an_mnv_before_a_run_at_the_contig_end_counts_alike_in_both_paths(
    tmp_path, path, tail, caplog
):
    # GA>CG before 8 T that end the contig (`tail` "") or end one base before it (`tail` "C"). 6
    # reads with the ALT's bases written with the block shifted are ALT (their gaps leave the length
    # as it is). 6 reads with one T fewer read to the end: where the C past the run ends the contig,
    # the aligner writes their T fewer as a deletion and the C tells them from REF and the ALT, so
    # they are another allele (RJ-36, RJ-9; decided); where the run ends it, it writes no gap (the
    # read ends inside the run), so they are plain MNP reads, ALT (RJ-4). An MNV's windows do not
    # grow through the run, so no read falls back to the previous classifier, and neither path
    # says so
    ref = LEFT_M + "GA" + "T" * 8 + tail
    alt = LEFT_M + "CG" + "T" * 8 + tail
    w = _World(tmp_path, ref)
    for s in (POS_M - 30, POS_M - 15, POS_M - 4):
        w.reads_of("ref", ref, [s], length=len(ref) - s, n=4)
        w.reads_of("alt", alt, [s], length=len(alt) - s, n=5)
    s = POS_M - 30
    n = len(alt) - s
    cigar = ((0, 30), (1, 1), (0, 1), (2, 1), (0, n - 32))
    for k in range(6):
        w.reads.append(make_read(f"shifted_{k}", alt[s:], s, cigar))
    fewer = (LEFT_M + "CG" + "T" * 7 + tail)[s:]
    pos, fewer_cigar = _align(ref, fewer, s)
    for k in range(6):
        w.reads.append(make_read(f"fewer_{k}", fewer, pos, fewer_cigar))
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        _rs.reset_log_caching()
        (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    said = [r.getMessage() for r in caplog.records if "could not be judged" in r.getMessage()]
    assert (c.rd, c.ad, c.partial_alt) == ((12, 21, 6) if tail else (12, 27, 0))
    assert len(fewer_cigar) == (3 if tail else 1)
    assert not said
    assert c.dp == 12 + 27


def _pair(name, first, second):
    """`first` as read 1 (forward) and `second` as read 2 (reverse) of one pair named `name`."""
    for r, flag, mate in ((first, 99, second), (second, 147, first)):
        r.query_name, r.flag = name, flag
        r.next_reference_id, r.next_reference_start = 0, mate.reference_start
    first.template_length = second.reference_end - first.reference_start
    second.template_length = -first.template_length
    return [first, second]


# what the mates of the untold reads below hold: (haplotype, start against POS_M, length)
_MATES = {
    "alt": (ALT_M, -15, 100),
    "ref": (REF_M, -15, 100),
    "partial": (LEFT_M + "CG" + "T" * 7 + RIGHT_M, -30, 60),
    "away": (ALT_M, 50, 80),
}


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("gap", [32, 34])
@pytest.mark.parametrize(
    "block,mate,counts",
    [
        ("CG", "alt", (12, 27, 0)),
        ("CG", "ref", (18, 15, 0)),
        ("CG", "partial", (12, 15, 12)),
        ("CG", "untold", (12, 15, 0)),
        ("CG", "away", (12, 15, 0)),
        ("CG", None, (12, 15, 0)),
        ("GA", "ref", (24, 15, 0)),
        ("GA", "alt", (12, 21, 0)),
        ("GA", "partial", (12, 15, 12)),
    ],
)
def test_an_mnv_read_whose_bases_tell_neither_run_length_takes_its_mates_call(
    tmp_path, path, gap, block, mate, counts
):
    # 6 reads with the block `block` and one T more, written with the T inserted right past the
    # block or 2 bases into the run (`gap` bases from the read's start), that end 6 T into it: no
    # base they read tells the allele as it is from the one with the run one T longer, so by their
    # own bases they are depth only (RJ-36). Each takes its mate's call: another allele where its
    # mate is one (partial), REF or the ALT where its mate's call is its block's own; depth only
    # where its mate's call is the other allele's, where its mate is depth only too, is not at the
    # row, or is absent (RJ-36's mate rule). Its fragment holds its mate's call already. In both
    # paths
    w = _mnv_world(tmp_path)
    s = POS_M - 30
    seq = (LEFT_M + block + "T" * 9 + RIGHT_M)[s : s + 30 + 2 + 6]
    cigar = ((0, gap), (1, 1), (0, 37 - gap))
    for k in range(6):
        untold = make_read(f"untold_{k}", seq, s, cigar)
        if mate is None:
            w.reads.append(untold)
        elif mate == "untold":
            w.reads.extend(_pair(f"pair_{k}", untold, make_read("m", seq, s, cigar, flag=16)))
        else:
            hap, at, length = _MATES[mate]
            m = hap[POS_M + at : POS_M + at + length]
            pos, m_cigar = _align(REF_M, m, POS_M + at)
            w.reads.extend(_pair(f"pair_{k}", untold, make_read("m", m, pos, m_cigar, flag=16)))
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == counts
    mates_here = 6 if mate in ("alt", "ref", "partial", "untold") else 0
    assert c.dp == 12 + 15 + 6 + mates_here
    assert c.any_alt == c.ad + c.partial_alt
    # the pairs' fragments take the mates' calls, whatever the untold reads' calls
    pairs = 6 if mate is not None else 0
    assert c.dpf == 12 + 15 + 6 * (mate is None) + pairs
    _invariants(c)


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("mate,final", [("alt", "ALT"), ("partial", "partial"), ("ref", "depth")])
def test_an_untold_mnv_reads_last_read_call_line_is_its_count(tmp_path, caplog, path, mate, final):
    # the trace names the call each read counts as: an untold read's call line is written again
    # once its mate's call is known (RJ-36's mate rule), so its last line is the call it counts as
    w = _mnv_world(tmp_path)
    s = POS_M - 30
    seq = (LEFT_M + "CG" + "T" * 9 + RIGHT_M)[s : s + 38]
    hap, at, length = _MATES[mate]
    m = hap[POS_M + at : POS_M + at + length]
    pos, m_cigar = _align(REF_M, m, POS_M + at)
    for k in range(6):
        untold = make_read("u", seq, s, ((0, 32), (1, 1), (0, 5)))
        w.reads.extend(_pair(f"pair_{k}", untold, make_read("m", m, pos, m_cigar, flag=16)))
    caplog.clear()
    with caplog.at_level(5, logger="_rs.counting.engine"):
        _rs.reset_log_caching()
        (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    _invariants(c)
    last = {}
    for r in caplog.records:
        msg = r.getMessage()
        if msg.startswith("read call ") and " mate=1 " in msg:
            kv = dict(t.split("=", 1) for t in msg.split() if "=" in t)
            if kv["alt"] == "true":
                call = "ALT"
            elif kv["ref"] == "true":
                call = "REF"
            elif kv["partial"] != "0":
                call = "partial"
            else:
                call = "depth"
            last[kv["read"]] = (call, kv["rule"])
    assert last == {f"pair_{k}": (final, "mate_call") for k in range(6)}


def _add_untold(w, block, mate, cigar=((0, 32), (1, 1), (0, 5))):
    """6 reads with the block `block` and one T more, written with `cigar`, that end 6 T into the
    run; each paired with a mate holding what `_MATES[mate]` holds, or alone (`mate` None)."""
    s = POS_M - 30
    seq = (LEFT_M + block + "T" * 9 + RIGHT_M)[s : s + 38]
    for k in range(6):
        untold = make_read(f"untold_{k}", seq, s, cigar)
        if mate is None:
            w.reads.append(untold)
            continue
        hap, at, length = _MATES[mate]
        m = hap[POS_M + at : POS_M + at + length]
        pos, m_cigar = _align(REF_M, m, POS_M + at)
        w.reads.extend(_pair(f"pair_{k}", untold, make_read("m", m, pos, m_cigar, flag=16)))


# the MNV and its two SNVs, listed together
_GROUP_M = [(POS_M, "GA", "CG"), (POS_M, "G", "C"), (POS_M + 1, "A", "G")]


def _counted_listed(world, path, rows):
    """The counts of `rows`, listed together, over `world`'s reads on `path` (the rules path tells
    each row the others of its group)."""
    if path == "sequence":
        judged = _JudgeWorld(world.tmp_path, world.ref)
        judged.reads = world.reads
        return judged.count(rows)
    return world.count(rows, siblings=True)


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("gap", [32, 34])
@pytest.mark.parametrize(
    "block,mate,counts",
    [
        ("CG", "alt", (12, 27, 0)),
        ("CG", "ref", (18, 15, 0)),
        ("CG", "partial", (12, 15, 12)),
        ("CG", None, (12, 15, 0)),
        ("GA", "ref", (24, 15, 0)),
    ],
)
def test_an_untold_mnv_read_takes_its_mates_call_with_the_mnvs_snvs_listed(
    tmp_path, path, gap, block, mate, counts
):
    # the untold reads of the mate-rule test above, with the MNV's two SNVs listed beside it: at the
    # MNV row each still takes its mate's call, as with no SNV listed. The rules path's sibling
    # guards weigh an untold read as its block's call, so a listed SNV does not make it another
    # allele before its mate is read (RJ-36's mate rule)
    w = _mnv_world(tmp_path)
    _add_untold(w, block, mate, ((0, gap), (1, 1), (0, 37 - gap)))
    mnv, *_ = _counted_listed(w, path, _GROUP_M)
    assert (mnv.rd, mnv.ad, mnv.partial_alt) == counts
    assert mnv.any_alt == mnv.ad + mnv.partial_alt


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("mated", [True, False])
def test_an_mnv_read_with_its_block_shifted_is_not_ref_at_the_mnvs_snv_rows(tmp_path, path, mated):
    # the untold reads with the ALT block, written with the block shifted: the C inserted before it
    # (30M1I7M), so the aligned base at the first SNV is REF's G while the read's own base there is
    # C, and the aligned base at the second is a T. With ALT mates the MNV row counts them ALT
    # (RJ-36's mate rule); alone, depth only. At the SNV rows none counts REF (a genotyper judges
    # bases, not placement). The rules path's REF guard gives a read the MNV calls by an ALT block
    # to the MNV, so at G>C it is another allele, and at A>G its T is neither allele; the sequence
    # path reads each SNV's base and counts it ALT
    w = _mnv_world(tmp_path)
    _add_untold(w, "CG", "alt" if mated else None, ((0, 30), (1, 1), (0, 7)))
    got = [(c.rd, c.ad, c.partial_alt) for c in _counted_listed(w, path, _GROUP_M)]
    m = 6 if mated else 0
    snvs = {
        "rules": [(12, 15 + m, 6), (12, 15 + m, 0)],
        "sequence": [(12, 21 + m, 0), (12, 21 + m, 0)],
    }[path]
    assert got == [(12, 15 + 2 * m, 0), *snvs]


def _rna_counted(w, **kw):
    """The MNV row's counts over `w`'s reads in RNA mode on the rules path, the library
    reverse-stranded and the gene on the + strand."""
    fa, bam = write_contig(w.tmp_path, w.ref, w.reads)
    (pv,) = _rs.prepare_variants(
        [_rs.Variant("1", POS_M, "GA", "CG", "COMPLEX")], fa, 5, False, 1, True, read_judge="rules"
    )
    v = pv.variant
    v.gene_strand = "+"
    (c,) = count_checked(bam, [v], read_judge="rules", mode="rna", strandedness="reverse", **kw)
    _invariants(c)
    return c


def _gtf(tmp_path, exons):
    gtf = tmp_path / "t.gtf"
    gtf.write_text(
        "".join(
            f'1\tTEST\texon\t{s + 1}\t{e}\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
            for s, e in exons
        )
    )
    return str(gtf)


@pytest.mark.parametrize("block,mate,counts", [("CG", "alt", (27, 12)), ("GA", "ref", (15, 24))])
def test_an_untold_mnv_read_counts_its_mates_call_in_the_transcripts_counts(
    tmp_path, block, mate, counts
):
    # RNA, a two-exon transcript holding the MNV mid-exon: every output reads one final call per
    # read, so an untold read that takes its mate's call at the row takes it in the transcript's
    # read and fragment counts too (RJ-36's mate rule)
    w = _mnv_world(tmp_path)
    _add_untold(w, block, mate)
    c = _rna_counted(w, gtf_path=_gtf(tmp_path, [(0, 230), (240, len(REF_M))]))
    assert (c.ad, c.rd, c.dp) == (*counts, 39)
    assert c.transcript_read_counts == f"T1:{c.ad},{c.rd},{c.dp}"
    assert c.transcript_fragment_counts == f"T1:{c.adf},{c.rdf},{c.dpf}"


@pytest.mark.parametrize("block,mate,alt", [("CG", "alt", 27), ("GA", "ref", 15)])
def test_an_untold_mnv_reads_antisense_tally_is_the_same_with_strandedness_enforced(
    tmp_path, block, mate, alt
):
    # RNA, reverse-stranded, the gene on +: every read is antisense. With strandedness enforced an
    # antisense read counts nowhere, but the antisense columns tally it as they do without
    # enforcement, so an untold read takes its mate's call there too (RJ-36's mate rule)
    w = _mnv_world(tmp_path)
    _add_untold(w, block, mate)
    free = _rna_counted(w)
    enforced = _rna_counted(w, enforce_strandedness=True)
    assert (free.dp, free.antisense_depth, free.antisense_strand_alt_count) == (39, 39, alt)
    assert (enforced.antisense_depth, enforced.antisense_strand_alt_count) == (39, alt)
    assert (enforced.rd, enforced.ad, enforced.dp) == (0, 0, 0)


@pytest.mark.parametrize(
    "block,mate,totals", [("CG", "alt", (0, 6)), ("GA", "ref", (6, 0)), ("CG", "ref", (0, 0))]
)
def test_an_untold_mnv_read_votes_its_mates_call_in_the_junction_test(
    tmp_path, block, mate, totals
):
    # RNA, the MNV world on a reference with a second exon past it: the untold reads end 6 T into
    # the run and splice to the second exon. Each votes in the junction test (ASJD) as it counts at
    # the row: for its block where its mate's call is its block's, for neither where it is the
    # other allele's (RJ-36's mate rule)
    tail = _flank(200, 99)
    w = _World(tmp_path, REF_M + tail)
    w.reads_of("ref", REF_M, [POS_M - 30, POS_M - 15, POS_M - 4], n=4)
    w.reads_of("alt", ALT_M, [POS_M - 30, POS_M - 15, POS_M - 4], n=5)
    s = POS_M - 30
    seq = (LEFT_M + block + "T" * 9)[s : s + 38] + tail[:40]
    cigar = ((0, 32), (1, 1), (0, 5), (3, len(REF_M) - (s + 37)), (0, 40))
    hap, at, length = _MATES[mate]
    m = hap[POS_M + at : POS_M + at + length]
    pos, m_cigar = _align(REF_M, m, POS_M + at)
    for k in range(6):
        untold = make_read("u", seq, s, cigar)
        w.reads.extend(_pair(f"pair_{k}", untold, make_read("m", m, pos, m_cigar, flag=16)))
    gtf = _gtf(tmp_path, [(0, s + 37), (len(REF_M), len(w.ref))])
    c = _rna_counted(w, gtf_path=gtf)
    assert (c.asjd_n_ref_total, c.asjd_n_alt_total) == totals


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("past", [True, False])
def test_an_mnv_read_with_another_run_length_and_an_n_in_its_block_keeps_its_n(
    tmp_path, path, past
):
    # reads with C and an N at the MNV's block and one T more, written with the insertion in the
    # run: read past the run they are another allele, ending 6 T into it they are depth only
    # (RJ-36). Either way the N at a base where the alleles differ counts in n_count, as it does
    # for any other read of the row
    w = _mnv_world(tmp_path)
    if past:
        s = POS_M - 30
        seq = (LEFT_M + "CN" + "T" * 9 + RIGHT_M)[s : s + 70]
        for k in range(6):
            w.reads.append(make_read(f"other_{k}", seq, s, ((0, 32), (1, 1), (0, 37))))
    else:
        _add_untold(w, "CN", None)
    (c,) = _counted(w, path, [(POS_M, "GA", "CG")])
    assert (c.rd, c.ad, c.partial_alt) == (12, 15, 6 if past else 0)
    assert c.n_count == 6
    assert c.dp >= c.rd + c.ad
    assert c.dpf >= c.rdf + c.adf
    assert c.rd == c.rd_fwd + c.rd_rev
    assert c.ad == c.ad_fwd + c.ad_rev
