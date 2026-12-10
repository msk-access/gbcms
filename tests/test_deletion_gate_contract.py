"""The sequence judge at a long deletion, with the gate before the narrow band's certificate.

Mechanism. On the deletion's state the graph holds no base inside the deletion. A read of the
reference has its bases there (absent bases): it scores below the certificate's level on that
state, so the gate sends its narrow band to the programme at once. A carrier clipped where the
deletion starts has its clipped bases placed inside the deletion too, but each matches the base
one deletion length on (explained): the gate leaves its band to the certificate. Either way the
band's result is the programme's; the counts are the reads' own.

Shape (synthetic, as WES reads its long deletions): a 60-base deletion after the anchor at
0-based 600; reads of the reference through it, carriers written with it, and carriers clipped
where it starts (14 to 20 bases past it in the clip).
"""

import random

from helpers import count_bam_checked, make_read, write_contig

from gbcms import _rs

ARGS = (20, 20, True, True, True, False, False, False, 1)
A = 600  # the anchor (0-based)
L = 60  # the deletion's length
N = 100  # read length
REF_READS, WRITTEN, CLIPPED = 10, 8, 4


def _shape():
    """The contig and the reads: of the reference, carriers written with the deletion, carriers
    clipped where it starts."""
    rng = random.Random(9095)
    contig = "".join(rng.choice("ACGT") for _ in range(1200))
    hap = contig[: A + 1] + contig[A + 1 + L :]
    reads = []
    for i in range(REF_READS):  # through the whole deletion
        s = 565 + 3 * i
        reads.append(make_read(f"ref{i}", contig[s : s + N], s, ((0, N),)))
    for i in range(WRITTEN):
        s = 560 + 4 * i
        m1 = A + 1 - s
        reads.append(make_read(f"del{i}", hap[s : s + N], s, ((0, m1), (2, L), (0, N - m1))))
    for i in range(CLIPPED):  # aligned to the anchor, the bases past the deletion clipped
        s = 515 + 2 * i
        m1 = A + 1 - s
        reads.append(make_read(f"clip{i}", hap[s : s + N], s, ((0, m1), (4, N - m1))))
    return contig, reads


def test_a_long_deletion_counts_every_read_by_its_own_bases(tmp_path):
    """Reads of the reference through the deletion are REF and carriers ALT, written with the
    deletion or clipped where it starts; the counting invariants hold."""
    contig, reads = _shape()
    fa, bam = write_contig(tmp_path, contig, reads, "gate")
    ref = contig[A : A + 1 + L]
    pvs = _rs.prepare_variants(
        [_rs.Variant("1", A, ref, contig[A], "INDEL")], fa, 5, False, 1, True, read_judge="sequence"
    )
    (c,) = count_bam_checked(
        bam,
        [pv.variant for pv in pvs],
        [None] * len(pvs),
        *ARGS,
        read_judge="sequence",
        reference_fasta=fa,
    )
    assert c.dp >= c.rd + c.ad and c.dpf >= c.rdf + c.adf
    assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev
    assert (c.rd, c.ad) == (REF_READS, WRITTEN + CLIPPED), (c.rd, c.ad, c.dp)
