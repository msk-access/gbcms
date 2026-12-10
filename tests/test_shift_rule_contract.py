"""The sequence judge on both kinds of narrow band: one the length changes near the read
widen, and one no length change widens.

Mechanism. The certificate runs on a read's narrow band only where the length changes near
the read widen it past the slack. At a long deletion every read's band is widened, so the
certificate decides it (or the gate sends it on); at an SNV with no length change near, no
band is widened, so the programme runs it, as on develop. Either gives the band's same
result; the counts are the reads' own.

Shape (synthetic, in one BAM): a 60-base deletion after the anchor at 0-based 600, with reads
of the reference through it and carriers written with it; an SNV at 0-based 1800, with reads
of the reference, carriers of its ALT and reads of a third base (neither). Reads lie on both
strands.
"""

import random

from helpers import count_bam_checked, make_read, write_contig

from gbcms import _rs

ARGS = (20, 20, True, True, True, False, False, False, 1)
A = 600  # the deletion's anchor (0-based)
L = 60  # the deletion's length
B = 1800  # the SNV (0-based)
N = 100  # read length
DEL_REF, DEL_ALT = 10, 8
SNV_REF, SNV_ALT, SNV_OTHER = 12, 9, 3


def _flag(i):
    return 16 if i % 2 else 0  # alternate strands


def _shape():
    """The contig, the SNV's ALT, and the reads at both sites."""
    rng = random.Random(5153)
    contig = "".join(rng.choice("ACGT") for _ in range(2400))
    alt, other = [b for b in "ACGT" if b != contig[B]][:2]
    hap = contig[: A + 1] + contig[A + 1 + L :]
    reads = []
    for i in range(DEL_REF):  # through the whole deletion
        s = 565 + 3 * i
        reads.append(make_read(f"dref{i}", contig[s : s + N], s, ((0, N),), flag=_flag(i)))
    for i in range(DEL_ALT):
        s = 560 + 4 * i
        m1 = A + 1 - s
        reads.append(
            make_read(f"ddel{i}", hap[s : s + N], s, ((0, m1), (2, L), (0, N - m1)), flag=_flag(i))
        )
    for k, (base, n) in enumerate(((contig[B], SNV_REF), (alt, SNV_ALT), (other, SNV_OTHER))):
        for i in range(n):
            s = B - 80 + 5 * i + k
            seq = contig[s:B] + base + contig[B + 1 : s + N]
            reads.append(make_read(f"s{k}_{i}", seq, s, ((0, N),), flag=_flag(i)))
    return contig, alt, reads


def test_both_band_kinds_count_every_read_by_its_own_bases(tmp_path):
    """At the deletion (widened bands) reads of the reference are REF and carriers ALT; at the
    SNV (bands no length change widens) reads of the reference are REF, carriers ALT and reads
    of a third base neither; the counting invariants hold at both."""
    contig, alt, reads = _shape()
    fa, bam = write_contig(tmp_path, contig, reads, "shift")
    variants = [
        _rs.Variant("1", A, contig[A : A + 1 + L], contig[A], "INDEL"),
        _rs.Variant("1", B, contig[B], alt, "SNP"),
    ]
    pvs = _rs.prepare_variants(variants, fa, 5, False, 1, True, read_judge="sequence")
    counts = count_bam_checked(
        bam,
        [pv.variant for pv in pvs],
        [None] * len(pvs),
        *ARGS,
        read_judge="sequence",
        reference_fasta=fa,
    )
    assert len(counts) == 2
    for c in counts:
        assert c.dp >= c.rd + c.ad and c.dpf >= c.rdf + c.adf
        assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev
    d, s = counts
    assert (d.rd, d.ad) == (DEL_REF, DEL_ALT), (d.rd, d.ad, d.dp)
    assert (s.rd, s.ad, s.dp) == (SNV_REF, SNV_ALT, SNV_REF + SNV_ALT + SNV_OTHER), (
        s.rd,
        s.ad,
        s.dp,
    )
    assert min(s.rd_fwd, s.rd_rev, s.ad_fwd, s.ad_rev) > 0, "reads on both strands at the SNV"
