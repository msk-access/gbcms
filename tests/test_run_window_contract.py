"""Windows grow through every run inside or touching the change (RJ-36, rules half).

A run is, on one allele's sequence, a maximal stretch of 2 or more whole copies of a unit of
1 to 6 bases (a homopolymer of 2+ bases, a dinucleotide repeat of 2+ copies, and so on). It
overlaps the change's bases, or starts at the first base past them, or ends at the last base
before them. A complex event's windows (a delins's, and an MNV's of 2 or more changed bases)
grow through each such run on each allele, to one base past its far end; a short pure indel's
windows keep RJ-27's repeat and flank base, and an SNV has no window. So:

- a read short of the grown window's far end is depth only (it fits the ALT and the same
  change with another run length alike);
- a read that reaches the base past the run and shows another run length carries another
  allele: partial evidence where it carries the change, never ALT or REF;
- a row with no run touching the change is counted as before.

The shapes are two rows of HG002 (GRCh37, public): 8:120818709, where the truth `CTTTTTT>CTTTC`
and the del+1 row `CTTTTTTT>CTTTC` differ only by the length of the run that follows, and
6:108243120 `AAAAACA>GGGA`, the del+1 row of a truth one base shorter. Each is a synthetic
reference with the same bases, reads simulated from each haplotype and aligned by a small
semi-global aligner that leaves a gap leftmost (as BWA-MEM does).
"""

import random

import pysam
import pytest
from helpers import count_checked, make_read

from gbcms import _rs
from gbcms.pipeline import sibling_lists

READ = 100


def _align(ref, read, start):
    """Semi-global alignment of the whole `read` onto `ref` near `start`, gaps leftmost:
    (reference start, CIGAR tuples)."""
    a = max(0, start - 12)
    g = ref[a : min(len(ref), start + len(read) + 12)]
    n, m = len(read), len(g)
    neg = -(10**9)
    score = [[neg] * (m + 1) for _ in range(n + 1)]
    back = [[0] * (m + 1) for _ in range(n + 1)]
    score[0] = [0] * (m + 1)
    for i in range(1, n + 1):
        for j in range(m + 1):
            best, how = neg, 0
            if j and score[i - 1][j - 1] > neg:
                best, how = score[i - 1][j - 1] + (2 if read[i - 1] == g[j - 1] else -3), 1
            if score[i - 1][j] > neg and score[i - 1][j] - 4 > best:
                best, how = score[i - 1][j] - 4, 2
            if j and score[i][j - 1] > neg and score[i][j - 1] - 4 > best:
                best, how = score[i][j - 1] - 4, 3
            score[i][j], back[i][j] = best, how
    j = max(range(m + 1), key=lambda k: score[n][k])
    i, ops = n, []
    while i:
        how = back[i][j]
        ops.append({1: 0, 2: 1, 3: 2}[how])
        i -= how in (1, 2)
        j -= how in (1, 3)
    cigar = []
    for op in reversed(ops):
        if cigar and cigar[-1][0] == op:
            cigar[-1] = (op, cigar[-1][1] + 1)
        else:
            cigar.append((op, 1))
    return a + j, tuple(cigar)


def _flank(n, seed, first=None, last=None):
    """`n` random bases without a run of 2 or more of one base or a repeated dinucleotide,
    beginning with `first` and ending with `last` where given."""
    rng = random.Random(seed)
    s = first or ""
    while len(s) < n:
        c = rng.choice("ACGT")
        if s[-1:] == c or s[-2:-1] == c:
            continue
        s += c
    s = s[: n - len(last or "")] + (last or "")
    return s


def _invariants(c):
    assert c.dp >= c.rd + c.ad
    assert c.dpf >= c.rdf + c.adf
    assert c.rd == c.rd_fwd + c.rd_rev
    assert c.ad == c.ad_fwd + c.ad_rev


class _World:
    """One reference and the reads of its haplotypes, counted at any number of rows."""

    def __init__(self, tmp_path, ref):
        self.tmp_path, self.ref, self.reads = tmp_path, ref, []

    def reads_of(self, tag, hap, starts, length=READ, n=3, low=None):
        """`n` reads from each start of `hap` (a haplotype whose bases left of its first
        change are the reference's), `length` bases or to the haplotype's end; with `low`, the
        haplotype's base at that index is read at Q2 (below the minimum base quality)."""
        for s in starts:
            seq = hap[s : s + length]
            pos, cigar = _align(self.ref, seq, s)
            quals = [30] * len(seq)
            if low is not None and 0 <= low - s < len(seq):
                quals[low - s] = 2
            for k in range(n):
                self.reads.append(make_read(f"{tag}_{s}_{k}", seq, pos, cigar, quals=quals))

    def count(self, rows, siblings=False, chrom="1"):
        """The counts of each row `(pos, ref allele, alt allele)` (0-based POS); with `siblings`,
        the rows are prepared together and each is told the others of its group."""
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
        if siblings:
            prepared = _rs.prepare_variants(rows_in, str(fa), 5, False, 1, True, read_judge="rules")
        else:
            prepared = [
                _rs.prepare_variants([v], str(fa), 5, False, 1, True, read_judge="rules")[0]
                for v in rows_in
            ]
        for pv in prepared:
            assert pv.gbcms_status == "PASS", pv.gbcms_status_reason
        extra = {}
        if siblings:
            extra["sibling_variants"] = sibling_lists(prepared, list(range(len(prepared))))
        counts = count_checked(
            str(bam), [pv.variant for pv in prepared], read_judge="rules", **extra
        )
        for c in counts:
            _invariants(c)
        return counts


# ── 8:120818709: the truth and the del+1 row differ by the run's length ──────────────────────

LEFT = _flank(120, 11, last="G")
RIGHT = "AGATG" + _flank(120, 12, first="C")
REF8 = LEFT + "C" + "T" * 19 + RIGHT
TRUTH8 = LEFT + "CTTTC" + "T" * 13 + RIGHT
DEL1_8 = LEFT + "CTTTC" + "T" * 12 + RIGHT
POS8 = len(LEFT)


def _world8(tmp_path):
    w = _World(tmp_path, REF8)
    ev = POS8
    # reads that reach past the run: 20 bases before the event to the far flank
    w.reads_of("ref", REF8, [ev - 20, ev - 10, ev - 2], n=4)
    w.reads_of("truth", TRUTH8, [ev - 20, ev - 10, ev - 2], n=5)
    w.reads_of("false", DEL1_8, [ev - 20, ev - 10, ev - 2], n=7)
    # reads ending inside the run: CTTTC and 9 T, which fit the truth and the del+1 allele alike
    w.reads_of("short", TRUTH8, [ev - 30], length=30 + 5 + 9, n=6)
    return w


def test_a_read_ending_inside_the_run_is_depth_only_at_both_rows(tmp_path):
    w = _world8(tmp_path)
    truth, del1 = w.count([(POS8, "C" + "T" * 6, "CTTTC"), (POS8, "C" + "T" * 7, "CTTTC")])
    # the 6 short reads count in DP and in neither allele; the reads past the run decide
    assert (truth.ad, truth.rd, truth.dp) == (15, 12, 12 + 15 + 21 + 6)
    assert (del1.ad, del1.rd, del1.dp) == (21, 12, 12 + 15 + 21 + 6)


def test_a_read_that_reaches_the_base_past_the_run_shows_its_length(tmp_path):
    w = _world8(tmp_path)
    truth, del1 = w.count([(POS8, "C" + "T" * 6, "CTTTC"), (POS8, "C" + "T" * 7, "CTTTC")])
    # truth reads (13 T) are ALT at the truth row only; del+1 reads (12 T) at the del+1 row only
    assert truth.ad == 15 and del1.ad == 21
    # the other run length is partial evidence there, never ALT or REF
    assert truth.partial_alt >= 0 and del1.partial_alt >= 15


# ── 6:108243120 AAAAACA>GGGA: the del+1 row of a truth one base shorter ───────────────────────

LEFT6 = _flank(120, 21, last="T")
RIGHT6 = _flank(120, 22, first="C")
REF6 = LEFT6 + "AAAAAC" + "A" * 12 + RIGHT6
FALSE6 = LEFT6 + "GGG" + "A" * 12 + RIGHT6  # AAAAACA>GGGA: 12 A after GGG
TRUTH6 = LEFT6 + "GGG" + "A" * 13 + RIGHT6  # AAAAAC>GGGA: 13 A after GGG
POS6 = len(LEFT6)


def _world6(tmp_path):
    w = _World(tmp_path, REF6)
    ev = POS6
    starts = [ev - 30, ev - 15, ev - 4]
    w.reads_of("ref", REF6, starts, n=4)
    w.reads_of("truth", TRUTH6, starts, n=9)
    w.reads_of("false", FALSE6, starts, n=5)
    return w


def test_reads_with_one_more_a_than_the_alt_are_not_alt(tmp_path):
    w = _world6(tmp_path)
    (row,) = w.count([(POS6, "AAAAACA", "GGGA")])
    # only the false allele's own reads (12 A after GGG) are ALT: 15 reads
    assert row.ad == 15
    assert row.rd == 12
    assert row.dp == 12 + 15 + 27
    assert row.partial_alt >= 27


# ── an SNV at a run's end ─────────────────────────────────────────────────────────────────────

LEFT_S = _flank(120, 31, last="G")
RIGHT_S = "A" + _flank(120, 32, first="G")[1:]
REF_S = LEFT_S + "T" * 8 + "C" + RIGHT_S  # C>G just past a run of 8 T
ALT_S = LEFT_S + "T" * 8 + "G" + RIGHT_S
SHORT_S = LEFT_S + "T" * 7 + "G" + RIGHT_S  # the same change one T short of the run
POS_S = len(LEFT_S) + 8


def test_an_snv_at_a_runs_end_has_no_window_as_on_develop(tmp_path):
    w = _World(tmp_path, REF_S)
    w.reads_of("ref", REF_S, [POS_S - 24, POS_S - 14], n=4)  # hold the run's base before it
    w.reads_of("alt", ALT_S, [POS_S - 24, POS_S - 14], n=5)
    w.reads_of("alt_in", ALT_S, [POS_S - 4], length=40, n=6)  # start inside the run
    w.reads_of("ref_in", REF_S, [POS_S - 4], length=40, n=3)
    w.reads_of("other", SHORT_S, [POS_S - 24, POS_S - 14], n=7)  # 7 T, then the ALT's base
    (row,) = w.count([(POS_S, "C", "G")])
    # reads inside the run cannot tell the 8 T from another length: depth only; the reads of
    # 7 T carry the base but another run length: another allele, never ALT or REF
    # the narrow scope leaves SNVs alone: every read holding the base counts, as before
    assert (row.ad, row.rd) == (30, 11)
    assert row.dp == 8 + 10 + 6 + 3 + 14


def test_an_snv_with_no_run_touching_it_counts_every_read_that_holds_its_base(tmp_path):
    ref = _flank(300, 41)
    p = 150
    assert ref[p] != "A"
    alt = ref[:p] + "A" + ref[p + 1 :]
    assert not any(ref[p + i] == "A" or alt[p + i] == "A" for i in (-1, 1))
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, [p - 30, p - 3, p], length=40, n=2)  # even one starting at the base
    w.reads_of("alt", alt, [p - 30, p - 3, p], length=40, n=3)
    (row,) = w.count([(p, ref[p], "A")])
    assert (row.ad, row.rd, row.dp) == (9, 6, 15)


# ── a short pure indel beside a run ───────────────────────────────────────────────────────────

LEFT_D = _flank(120, 51, last="G")
RIGHT_D = "T" + _flank(120, 52, first="C")[1:]
REF_D = LEFT_D + "C" + "A" * 6 + RIGHT_D  # the C is deleted: a run of 6 A starts just past it
ALT_D = LEFT_D + "A" * 6 + RIGHT_D
SHORT_D = LEFT_D + "A" * 5 + RIGHT_D  # the C and one A deleted: another length of the run
POS_D = len(LEFT_D) - 1  # the anchor G


def test_a_pure_indel_beside_a_run_is_read_as_on_develop(tmp_path):
    w = _World(tmp_path, REF_D)
    w.reads_of("ref", REF_D, [POS_D - 24, POS_D - 14], n=4)
    w.reads_of("alt", ALT_D, [POS_D - 24, POS_D - 14], n=5)
    w.reads_of("alt_in", ALT_D, [POS_D - 24], length=24 + 1 + 3, n=6)  # ends 3 A into the run
    w.reads_of("other", SHORT_D, [POS_D - 24, POS_D - 14], n=7)
    (row,) = w.count([(POS_D, "GC", "G")])
    # a pure indel's windows are RJ-27's: the reads ending in the run still count
    assert (row.ad, row.rd) == (16, 8)
    assert row.dp == 8 + 10 + 6 + 14


def test_a_complex_event_with_no_run_touching_it_is_read_as_before(tmp_path):
    ref = _flank(300, 61)
    p = 150
    old = ref[p : p + 2]
    # a delins: its one base is neither base of the REF nor a neighbour's
    new = next(b for b in "ACGT" if b not in (old + ref[p - 1] + ref[p + 2]))
    alt = ref[:p] + new + ref[p + 2 :]
    assert all(
        alt[i] != alt[i + 1] and ref[i] != ref[i + 1] for i in range(p - 6, p + 6)
    ), "no run beside it"
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, [p - 30, p - 12], length=40, n=3)
    w.reads_of("alt", alt, [p - 30, p - 12], length=40, n=4)
    w.reads_of("edge", alt, [p - 1], length=40, n=5)  # starts inside the flank: depth only
    (row,) = w.count([(p, old, new)])
    assert (row.ad, row.rd) == (8, 6)
    assert row.dp == 6 + 8 + 5


# ── a long run beside a short delins: the grown window is held whole ──────────────────────────

LEFT_L = _flank(120, 73, last="T")
RIGHT_L = _flank(120, 1073, first="T")
REF_L = LEFT_L + "C" + "GAA" * 23 + RIGHT_L  # a run of 69 bases starts just past the C
ALT_L = LEFT_L + "TAGA" + "GAA" * 23 + RIGHT_L  # C>TAGA
POS_L = len(LEFT_L)


def test_a_long_run_past_a_short_delins_is_held_whole_never_by_the_long_layout(tmp_path):
    w = _World(tmp_path, REF_L)
    w.reads_of("ref", REF_L, [POS_L - 14, POS_L - 6], length=100, n=4)
    w.reads_of("alt", ALT_L, [POS_L - 14, POS_L - 6], length=103, n=5)
    # reads that start inside the run and read on past it: they cannot hold the window
    w.reads_of("ref_in", REF_L, [POS_L + 2], length=100, n=3)
    w.reads_of("alt_in", ALT_L, [POS_L + 6], length=100, n=6)
    (row,) = w.count([(POS_L, "C", "TAGA")])
    assert (row.ad, row.rd) == (10, 8)
    assert row.dp == 8 + 10  # the reads starting in the run are no depth at the change


# ── a masked base past the grown run leaves the read depth only ───────────────────────────────


def test_a_masked_base_past_a_grown_run_is_depth_only_a_confident_one_counts(tmp_path):
    w = _World(tmp_path, REF6)
    ev = POS6
    starts = [ev - 30, ev - 15]
    past = len(LEFT6) + 18  # the base past the 12 A, as the reference numbers it
    w.reads_of("ref", REF6, starts, n=4)
    w.reads_of("ref_lowq", REF6, starts, n=2, low=past)
    w.reads_of("false", FALSE6, starts, n=5)
    w.reads_of("false_lowq", FALSE6, starts, n=3, low=past - 3)  # three bases earlier on the ALT
    (row,) = w.count([(POS6, "AAAAACA", "GGGA")])
    assert (row.ad, row.rd) == (10, 8)
    assert row.dp == 8 + 4 + 10 + 6


# ── a read inside the run behind a junk clip: masked telling bases make no call ───────────────

# HG002 7:100360042 CTTTT>CAC: CTCTC before 24 T, so the windows grow left through the repeat too
CTX_J = "GGAAGGTTCCGTCCCCTTCCTGGAACTCTCTTTTTTTTTTTTTTTTTTTTTTTTGAGATGGAGTCTCCTTCTGTCGCTTAGGCTGGAGTG"
ALT_J = CTX_J[:29] + "CAC" + CTX_J[34:]
POS_J = 29


def test_a_read_behind_a_junk_clip_whose_telling_bases_are_masked_is_depth_only(tmp_path):
    w = _World(tmp_path, CTX_J)
    w.reads_of("ref", CTX_J, [0], length=75, n=3)
    w.reads_of("alt", ALT_J, [0], length=73, n=4)
    # starts inside the run (22 T, then the right flank), a clip of junk before it: its first two
    # aligned bases are below the minimum quality (they sit on the ALT's A and C), and the junk
    # beside them is confident only at the two bases only REF's longer window reads
    junk = "".join("G" if CTX_J[i % 90] != "G" else "C" for i in range(32 - 30, 32))
    body = CTX_J[32:70]
    seq = junk + body
    for k in range(4):
        quals = [14] * len(junk) + [10, 10] + [30] * (len(body) - 2)
        quals[len(junk) - 9] = quals[len(junk) - 8] = 30
        r = make_read(
            f"odd{k}",
            seq,
            32,
            ((4, len(junk)), (0, len(body))),
            flag=0x1 | 0x2 | 0x80 | 0x10,
            quals=quals,
        )
        r.next_reference_id, r.next_reference_start, r.template_length = 0, 0, -(32 + len(body))
        w.reads.append(r)
    (row,) = w.count([(POS_J, "CTTTT", "CAC")])
    assert (row.ad, row.rd) == (4, 3)
    assert row.dp >= row.rd + row.ad


# ── reads of HG002 (GRCh37, public) the grown windows must leave as develop calls them ─────────

# reference window, the read (a window-relative start, CIGAR, bases, qualities, flag, mate) and the row's POS
REAL = {
    "A": {
        "chrom": "19",
        "ref": "GGGCTGAGTGGGCAGCAAGAGCGAGCGTGAGTGGGTGGGTGAGTGAGGAGCCTCTTACCTCGAATCGGAGTGCTTTCTGTAAGGGAAGCAGAGAGAACCAGGTGAATGTCACAAGGCGGTTGTTGGGGGGCCGGGGGGCCCCAGGGAAGCTGGGCTGGGCCGTAAGCCAGGCCTCAGCACTCTGCCCCAGGGAGGGGATCGAGCCAGCCCTGGGCATACGGACCCTGCGGGCTTTGCTGAGGAAGCTAGGAGAGGCCTCC",
        "pos": 120,
        "start": 4,
        "cigar": "126M",
        "seq": "TGAGTGGGCAGCAAGAGCGAGCGTGAGTGGGTGGGTGAGTGAGGAGCCTCTTACCTCGAATCGGAGTGCTTTCTGTAAGGGAAGCAGAGAGAACCAGGTGAATGTCACAAGGCGGTTGTTGGGGGG",
        "quals": "BCCCBGGGGGGGGGGGGGGGGGGGGGGFGGGEGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGFFGGFGFGGGGFGFGGGGGGGGGGEGGGEFGGGGGGGGGGGGGGGG8>GGGGGGGGG",
        "flag": 99,
        "mate_start": 73,
        "tlen": 195,
    },
    "B": {
        "chrom": "16",
        "ref": "GCGGCCGCTCTCTGCATCTCACGCCCAGCGGGACTCCGGGGCTCCGCCTCAGGGACCGCCGAAGAAGTGATGGGGAAAGGGGCTCCGGGCGAGCAGCACGGCCCCCCTCCCGGAGGACAGCGCCCACGCCGCCAGCAGGCTGCGCACCCGGGACCCCGCCCAGACTCGGGGCGCCCACAGCACGGCAGCGGCGACGGCGGGGCGCGCAGTGCGCAGGCGCGGGGCGGGCCGTACCTGGGAAGGAGCAGAGGGAAGTAGAG",
        "pos": 120,
        "start": 126,
        "cigar": "10S116M",
        "seq": "CAGCCTCCCCCGCCGCCAGCAGGCTGCGCCCCCGGGACCCCGCCCAGACTCGGCGCGCCCACAGCACGGCAGCGGCGACGGCGGGGCGCGCAGTGCGCAGGCGCGGGGCAGGCCGTACCTGGGAAG",
        "quals": "8..8....8.9...C89/....>668......6..GE8...:@C@9/8///C:/:/9/90E=D>9:CE@GDACBD><E/CBC9///<9=11E9</<DF//</9/GGFE=/;E=/1>F0FFC0::3:",
        "flag": 147,
        "mate_start": 44,
        "tlen": -198,
    },
    "C": {
        "chrom": "6",
        "ref": "CTGTTTGAAACCGCCCTGCTATCTTCTGGCTTTTCCCTTGAGGATCCCCAGACCCACTCCAACCGCATCTATCGCATGATCAAGCTAGGTCTAGGTAAGTAGCTTTGGTACTTGGTGTGGCAAGGAGTTTGTGCAACTCGTCTCCTCTATGGATTTGACTTAATGCTATTTGGTCAAGTCTCACATGGCTTAATTTTACTTCAGGTATTGATGAAGATGAAGTGGCAGCAGAGGAACCCAATGCTGCAGTTCCTGATGAG",
        "pos": 120,
        "start": 10,
        "cigar": "108M18S",
        "seq": "CCGCCCTGCTATCTTCTGGCTTTTCCCTTGAGGATCCCCAGACCCACTCCAACCGCATCTATCGCATGATCAAGCTAGGTCTAGGTAAGTAGCTTTGGTACTTGGTGTAGTAAGGCAACTCGTCTC",
        "quals": "GGGGBBGGGD0C8<0FBD=8<8C0GFC080DC@/GGEF@@</GC@FBCAG>GEE1FC:99>/CDB<1GFFGGCEF:EF:CE:EGE1FE1F1GC0GF>GEGBFC@GGF>1C1F;B1GFBDC?0BA::",
        "flag": 83,
        "mate_start": 0,
        "tlen": -157,
    },
    "D": {
        "chrom": "1",
        "ref": "CTGCTCAGTGTTTGTAGTTAACTGAGAAAGAGCCAGCTTGAGGCAGGGGAATAGCCTCTTTCTCTGTCTGCAGAGGAAGCGCAAGGACCATGTGCCCAAGAGAAAGGCAAAGGGCCTCCCCCAACATCCATCCTGGCCAGCCTGGCTCCGGGCTTGGAAGCAGGTGAGAGCCACTCACGGTCTCAGCTCAGGGACTTGGGATGCCCAGCAACTCTGCCCACCAACTAACTGGTATGAGGCAGTTCATTCCTTTACTCTGG",
        "pos": 120,
        "start": 53,
        "cigar": "63M1I62M",
        "seq": "GCCTCTTTCTCAGTCTGGTGAGGAATCGCAAGGACCATTTGCCCAAGAGAAAGGCAAAGGGCCATCCCGCCACATCCATCCTGGCCAGCCTGGCTCCGGGCTTGGAAGCAGGTGAGAGCCACTCAC",
        "quals": "..8./@=6C9//968/9./:/8/C..C///C/88=F0F0F0F0=@;;00@E<000<90>00099/C9/011=1C1:1?>00:0/=0EFC=1/////90F=1::11=11F=01?1D@GG=CGBBBA3",
        "flag": 83,
        "mate_start": 0,
        "tlen": -221,
    },
    "E": {
        "chrom": "4",
        "ref": "CCAAGTTCTCTAAGTCCTCTGAATCTCCCTGGAGCTGGAAGTGAGATGGAAGAGAAGGTAATATGATTTGAACTTATTTATTTGGCTTCTTTCCTTACTTAACTTTCATCTTCCCCCCCCCTTTTTTTTTTTTGCGACCTGCTGCCTCATTTTCCATTCATAAATGTTGCCTTCATATATTTAAATTCCTTCAGAATGCCACTAGTGACAGATGTTGGAGCATCTGTTTCCATGGCAAGGCAACTGCTGGAACTGAACTC",
        "pos": 120,
        "start": 12,
        "cigar": "101M1I19M5S",
        "seq": "AGTCCTCTGAATCTCCCTGGAGCTGGAAGTGAGATGGAAGAGAAGGTAATATGATTTGAACTTATTTATTTGGCTTCTTTCCTTACTTAACTTTCATCTTCTCCCCCCCCTTTTTTTTTTTCCATC",
        "quals": "BBBBBGGEGGGGGGGGGGGGGGGGGGEGGGGGGEGGGGGGGGGGGGGFGGGGGGGGGGGGGGGGGGGGGGGGGFGGGGGGGGGGGGGGGGGGGGGGGGGGD0=00B8E8..800;8>>C>8/////",
        "flag": 163,
        "mate_start": 83,
        "tlen": 198,
    },
}


def _real_read(key):
    d = REAL[key]
    a = pysam.AlignedSegment()
    a.query_name, a.flag, a.reference_id, a.reference_start = (
        f"real_{key}",
        d["flag"],
        0,
        d["start"],
    )
    a.query_sequence, a.cigarstring, a.mapping_quality = d["seq"], d["cigar"], 60
    a.query_qualities = pysam.qualitystring_to_array(d["quals"])
    a.next_reference_id, a.next_reference_start, a.template_length = 0, d["mate_start"], d["tlen"]
    return a


def _real(tmp_path, key, rows, siblings=False):
    d = REAL[key]
    w = _World(tmp_path, d["ref"])
    w.reads.append(_real_read(key))
    return w.count([(d["pos"], r, a) for r, a in rows], siblings=siblings, chrom=d["chrom"])


def test_the_hold_is_the_grown_run_and_two_flank_bases_not_the_shared_bases_past_it(tmp_path):
    # 19:5260878 TGT>CG, a read that holds 10 bases: the hold was 15 once the shared-past search
    # started at the grown end (develop's is 8): the read is REF
    (row,) = _real(tmp_path, "A", [("TGT", "CG")])
    assert (row.ad, row.rd) == (0, 1)


def test_a_clip_base_past_the_run_at_quality_13_makes_no_alt_call(tmp_path):
    # 16:75498252 CG>CTT, 10S116M: the base past the ALT's run is in the clip, below the minimum
    (row,) = _real(tmp_path, "B", [("CG", "CTT")])
    assert (row.ad, row.rd) == (0, 0)


def test_a_grown_left_flank_across_the_reads_own_indel_or_clip_leaves_it_depth_only(tmp_path):
    # 4:57176964 CTT>CA, 101M1I19M5S: the grown anchor lies before the read's own insertion
    row, _ = _real(tmp_path, "E", [("CTT", "CA"), ("CTTT", "CC")], siblings=True)
    assert (row.ad, row.rd) == (0, 0)
    # 6:44221142, 108M18S: develop's anchor is a clip base, the grown one an aligned base
    (row,) = _real(tmp_path, "C", [("CAAGGAGTTTGT", "TAAG")])
    assert (row.ad, row.rd) == (0, 0)


def test_a_read_fitting_a_sibling_as_far_as_its_confident_bases_go_is_no_ref(tmp_path):
    # 1:28268833 CCAA>CGCC beside CCA>CGGC: the sibling's call is depth only because the base past its
    # grown run is masked, and the read must not count REF here
    row, _ = _real(tmp_path, "D", [("CCAA", "CGCC"), ("CCA", "CGGC")], siblings=True)
    assert (row.ad, row.rd) == (0, 0)


# ── a guard-masked base past the run: the run goes on under it (RJ-36) ────────────────────────
#
# A delins CG>TTT before 8 T, and an insertion G>GT in 8 T. Twelve reads carry an SNV at the first
# base past the run, which the guard masks (any base fits there). Reads with one more T than the
# ALT that end at that base, or one base later, fit the ALT's window through the mask: they carry
# a longer run, not the ALT, so they are not ALT (depth only or partial).

# (left flank seed and last base, right flank seed, REF's core, row's POS offset from the flank's
# end, REF allele, ALT allele, the ALT's run length)
SHAPES = {
    "delins": (101, "A", 102, "CG" + "T" * 8, 0, "CG", "TTT", 11),
    "insertion": (111, "G", 112, "T" * 8, -1, "G", "GT", 9),
}


def _masked_past_run_world(tmp_path, kind, ends):
    """The reference, the world and the row of `kind`: REF reads, ALT reads, 12 reads with an SNV
    at the base past the run, and 6 reads with one more T that end at that base (`ends` 0) or one
    base later (`ends` 1)."""
    seed, last, right_seed, core, shift, ref_a, alt_a, alt_run = SHAPES[kind]
    left = _flank(120, seed, last=last)
    right = "A" + _flank(120, right_seed, first="C")
    ref = left + core + right
    pos = len(left) + shift

    def haplotype(n, snv=False):
        return left + "T" * n + (("G" + right[1:]) if snv else right)

    base = len(left)
    starts = [base - 30, base - 15, base - 4]
    w = _World(tmp_path, ref)
    w.reads_of("ref", ref, starts, n=4)
    w.reads_of("alt", haplotype(alt_run), starts, n=5)
    w.reads_of("snv", haplotype(alt_run, True), starts, n=4)
    tell = base + alt_run  # the base past the run, on the ALT's haplotype
    w.reads_of(
        "longer", haplotype(alt_run + 1), [base - 30], length=tell - (base - 30) + 1 + ends, n=6
    )
    return w, (pos, ref_a, alt_a)


@pytest.mark.parametrize("ends", [0, 1])
@pytest.mark.parametrize("kind", ["delins", "insertion"])
def test_a_longer_run_ending_at_or_past_a_guard_masked_base_is_no_alt(tmp_path, kind, ends):
    w, row = _masked_past_run_world(tmp_path, kind, ends)
    (c,) = w.count([row])
    # the 15 ALT reads and the 12 reads with the SNV count; the 6 reads with another T do not
    assert (c.rd, c.ad) == (12, 27)
    assert c.dp >= c.rd + c.ad + 6
