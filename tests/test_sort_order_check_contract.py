"""A BAM or CRAM whose records are out of coordinate order is refused, never counted with no word.

gbcms reads each bin through the file's index. htslib's region reader stops at the first record
that starts at or past the region's end, so on a file whose records are out of order it misses the
records that come later in the file. The engine checks the order of the records that it reads: the
first 10,000 records of the file at open, and the records of each bin's fetch, read on past the
bin's end. Where it sees records out of order, it stops the sample with an error that names the
file. The checks detect disorder that they read; they do not prove that a file is sorted. A sorted
file counts as before.

A refused sample fails as any sample that raises (``test_hi1_exit_codes.py``): it has no MAF, its
observations Parquet is discarded, the other samples are written, and the run exits 1.
"""

import shutil

import pysam
import pytest
from helpers import assert_same_counts, count_checked, read_maf_output
from typer.testing import CliRunner

from gbcms import _rs as gbcms_rs
from gbcms.cli import app

runner = CliRunner()

LEN = 2_000
CONTIG = "".join("ACGT"[(i * 7 + i // 3) % 4] for i in range(LEN))
POS0 = 200  # 0-based SNV position
REF = CONTIG[POS0]
ALT = "A" if REF != "A" else "C"
HEADER = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": LEN}]}
CURE = "sort it (samtools sort) and index it again (samtools index)"


def _reference(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">chr1\n{CONTIG}\n")
    pysam.faidx(str(fasta))
    return fasta


def _read(name, start, length=60, alt=False):
    seq = list(CONTIG[start : start + length])
    if alt and start <= POS0 < start + length:
        seq[POS0 - start] = ALT
    a = pysam.AlignedSegment()
    a.query_name = name
    a.query_sequence = "".join(seq)
    a.flag = 16 if int(name[1:]) % 2 else 0
    a.reference_id = 0
    a.reference_start = start
    a.mapping_quality = 60
    a.cigartuples = [(0, length)]
    a.query_qualities = [30] * length  # type: ignore[assignment]
    return a


def _reads():
    """20 reads of 60 bases, one every 4 bases from 150 (names of one length, so records of one
    size), every third carrying the ALT."""
    return [_read(f"r{i:02d}", 150 + 4 * i, alt=i % 3 == 0) for i in range(20)]


def _write(path, reads, header=None, mode="wbu", reference=None):
    extra = {"reference_filename": str(reference)} if reference else {}
    with pysam.AlignmentFile(str(path), mode, header=header or HEADER, **extra) as fh:
        for r in reads:
            fh.write(r)


def _sorted_bam(tmp_path, name, reads=None, header=None):
    """An uncompressed, indexed BAM of the reads, in their (sorted) order."""
    path = tmp_path / f"{name}.bam"
    _write(path, _reads() if reads is None else reads, header)
    pysam.index(str(path))
    return path


def _unsorted_bam(tmp_path, name, reads=None, swap=(2, 10), header=None):
    """The reads with the starts of two of them swapped (out of coordinate order), read through
    the index of the sorted file: one layout (uncompressed, records of the same sizes), so the
    index loads, as an index made from another file can."""
    reads = _reads() if reads is None else reads
    twin = _sorted_bam(tmp_path, f"{name}_sorted_twin", reads, header)
    i, j = swap
    reads[i].reference_start, reads[j].reference_start = (
        reads[j].reference_start,
        reads[i].reference_start,
    )
    path = tmp_path / f"{name}.bam"
    _write(path, reads, header)
    assert path.stat().st_size == twin.stat().st_size, "one layout"
    shutil.copy(f"{twin}.bai", f"{path}.bai")
    return path


def _vcf(tmp_path):
    vcf = tmp_path / "v.vcf"
    vcf.write_text(
        f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length={LEN}>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr1\t{POS0 + 1}\t.\t{REF}\t{ALT}\t.\t.\t.\n"
    )
    return vcf


def _variant():
    return gbcms_rs.Variant("chr1", POS0, REF, ALT, "SNP")


_COUNTS = (
    "total_count",
    "ref_count",
    "alt_count",
    "total_count_fragment",
    "ref_count_fragment",
    "alt_count_fragment",
    "ref_count_forward",
    "ref_count_reverse",
    "alt_count_forward",
    "alt_count_reverse",
)


def _assert_counts_hold(row):
    n = {k: int(row[k]) for k in _COUNTS}
    assert n["total_count"] >= n["ref_count"] + n["alt_count"], row
    assert n["total_count_fragment"] >= n["ref_count_fragment"] + n["alt_count_fragment"], row
    assert n["ref_count"] == n["ref_count_forward"] + n["ref_count_reverse"], row
    assert n["alt_count"] == n["alt_count_forward"] + n["alt_count_reverse"], row


def _engine(bam, fasta):
    return gbcms_rs.count_bam_binned(
        str(bam),
        [_variant()],
        [None],
        20,
        20,
        True,
        True,
        True,
        False,
        False,
        False,
        1,
        reference_fasta=str(fasta),
    )


# ── The CLI: a refused sample fails alone, and the run exits 1 ────────────


def test_a_refused_sample_fails_alone_and_the_run_exits_1(tmp_path):
    fasta = _reference(tmp_path)
    good = _sorted_bam(tmp_path, "good_in")
    bad = _unsorted_bam(tmp_path, "bad_in")
    out = tmp_path / "out"
    args = ["dna", "-v", str(_vcf(tmp_path)), "-f", str(fasta), "-o", str(out)]
    args += ["-b", f"bad:{bad}", "-b", f"good:{good}", "--format", "maf", "--observations-parquet"]
    res = runner.invoke(app, args)
    assert res.exit_code == 1, res.output
    said = "".join(res.output.split())  # the console wraps long lines, a path too
    assert "recordsoutofcoordinateorderonchr1" in said and "bad_in.bam" in said, res.output
    # the refused sample has no MAF and no observations Parquet, not even a partial one; the
    # other sample's outputs are written
    assert sorted(p.name for p in out.iterdir()) == ["good.maf", "good.observations.parquet"]
    rows = list(read_maf_output(out / "good.maf"))
    assert len(rows) == 1
    for row in rows:
        _assert_counts_hold(row)
    assert int(rows[0]["alt_count"]) > 0 and int(rows[0]["ref_count"]) > 0, rows[0]


def test_a_refused_sample_writes_no_vcf_either(tmp_path):
    fasta = _reference(tmp_path)
    bad = _unsorted_bam(tmp_path, "bad_in")
    out = tmp_path / "out"
    args = ["dna", "-v", str(_vcf(tmp_path)), "-f", str(fasta), "-o", str(out)]
    res = runner.invoke(app, [*args, "-b", f"bad:{bad}", "--format", "vcf"])
    assert res.exit_code == 1, res.output
    said = "".join(res.output.split())  # the console wraps long lines, a path too
    assert "recordsoutofcoordinateorderonchr1" in said and "bad_in.bam" in said, res.output
    assert not out.exists() or sorted(p.name for p in out.iterdir()) == []


# ── The engine: the order error names the file, the contig, two positions and the cure ──


def test_check_c_refuses_a_bam_out_of_order_in_its_first_records(tmp_path):
    fasta = _reference(tmp_path)
    bad = _unsorted_bam(tmp_path, "bad")
    with pytest.raises(RuntimeError) as err:
        _engine(bad, fasta)
    message = str(err.value)
    assert message.startswith(f"{bad}: records out of coordinate order on chr1: "), message
    assert "within the file's first 10000 records" in message and message.endswith(CURE), message


def test_a_fetch_past_the_first_10000_records_refuses_a_bam_out_of_order(tmp_path):
    """Disorder past the first 10,000 records: check (c) passes. Two starts 50 bases apart swap
    (now 50,550 and 50,500, 1-based 50,551 and 50,501). The bin's fetch reads the record now at
    50,551 and then the next record that meets the bin (at 50,511, 1-based): the order error."""
    length = 60_000
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": length}]}
    contig = (CONTIG * (length // LEN + 1))[:length]
    fasta = tmp_path / "long.fa"
    fasta.write_text(f">chr1\n{contig}\n")
    pysam.faidx(str(fasta))

    def read(i):
        a = pysam.AlignedSegment()
        a.query_name = f"q{i:05d}"
        a.query_sequence = contig[5 * i : 5 * i + 50]
        a.flag = 0
        a.reference_id = 0
        a.reference_start = 5 * i
        a.mapping_quality = 60
        a.cigartuples = [(0, 50)]
        a.query_qualities = [30] * 50  # type: ignore[assignment]
        return a

    reads = [read(i) for i in range(10_200)]
    good = _sorted_bam(tmp_path, "long_good", [read(i) for i in range(10_200)], header)
    bad = _unsorted_bam(tmp_path, "long_bad", reads, swap=(10_100, 10_110), header=header)
    at = 50_560
    variant = gbcms_rs.Variant("chr1", at, contig[at], "A" if contig[at] != "A" else "C", "SNP")
    args = ([variant], [None], 20, 20, True, True, True, False, False, False, 1)
    (counts,) = gbcms_rs.count_bam_binned(str(good), *args, reference_fasta=str(fasta))
    assert counts.dp >= counts.rd + counts.ad and counts.dpf >= counts.rdf + counts.adf
    assert counts.rd == counts.rd_fwd + counts.rd_rev and counts.ad == counts.ad_fwd + counts.ad_rev
    assert counts.dp == 10
    with pytest.raises(RuntimeError) as err:
        gbcms_rs.count_bam_binned(str(bad), *args, reference_fasta=str(fasta))
    message = str(err.value)
    assert message.startswith(
        f"{bad}: records out of coordinate order on chr1: a record starting at 50511 follows "
        "one starting at 50551 among the records read for chr1:"
    ), message
    assert message.endswith(CURE), message


# ── CRAM: a sorted CRAM counts as its BAM; one out of order with its own index is refused ──


def test_a_sorted_cram_counts_as_its_bam(tmp_path):
    fasta = _reference(tmp_path)
    bam = _sorted_bam(tmp_path, "sorted")
    cram = tmp_path / "sorted.cram"
    _write(cram, _reads(), mode="wc", reference=fasta)
    pysam.index(str(cram))
    want = count_checked(str(bam), [_variant()], reference_fasta=str(fasta))
    got = count_checked(str(cram), [_variant()], reference_fasta=str(fasta))
    for c in got:
        assert c.dp >= c.rd + c.ad and c.dpf >= c.rdf + c.adf
        assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev
    assert got[0].ad > 0 and got[0].rd > 0
    assert_same_counts(got, want, "the CRAM against its BAM")


def test_an_unsorted_cram_with_its_own_index_is_refused(tmp_path):
    """htslib indexes a CRAM whose records are out of order (it checks where containers start,
    not the records in a slice), so the file opens with its own index."""
    fasta = _reference(tmp_path)
    reads = _reads()
    reads.insert(2, reads.pop(12))  # a read moved early
    cram = tmp_path / "moved.cram"
    _write(cram, reads, mode="wc", reference=fasta)
    try:
        pysam.index(str(cram))
    except pysam.SamtoolsError:
        pytest.skip("this htslib refuses to index a CRAM out of order")
    with pytest.raises(RuntimeError) as err:
        _engine(cram, fasta)
    message = str(err.value)
    assert message.startswith(f"{cram}: records out of coordinate order on chr1: "), message
    assert message.endswith(CURE), message


# ── Valid input the checks must not refuse ──────────────────────────────────


def test_a_queryname_header_over_records_in_position_order_counts_as_before(tmp_path):
    fasta = _reference(tmp_path)
    header = {**HEADER, "HD": {"VN": "1.6", "SO": "queryname"}}
    coord = _sorted_bam(tmp_path, "coord")
    qname = _sorted_bam(tmp_path, "qname", header=header)
    got = count_checked(str(qname), [_variant()], reference_fasta=str(fasta))
    want = count_checked(str(coord), [_variant()], reference_fasta=str(fasta))
    for c in got:
        assert c.dp >= c.rd + c.ad and c.dpf >= c.rdf + c.adf
        assert c.rd == c.rd_fwd + c.rd_rev and c.ad == c.ad_fwd + c.ad_rev
    assert_same_counts(got, want, "SO:queryname against SO:coordinate")
