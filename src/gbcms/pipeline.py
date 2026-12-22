"""
Pipeline Orchestrator: Manages the execution flow of gbcms.

This module handles:
1. Reading variants from input (VCF/MAF).
2. Preparing variants (MAF anchor, REF validation, left-alignment, ref_context)
   via the Rust ``prepare_variants()`` function.
3. Iterating over samples (BAM files).
4. Running the Rust-based counting engine for each sample.
5. Writing results to per-sample output files.
"""

import logging
import threading
import time
import types
from collections import Counter
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from rich.console import Console
from rich.progress import (
    BarColumn,
    Progress,
    SpinnerColumn,
    TaskProgressColumn,
    TextColumn,
    TimeRemainingColumn,
)

from .core.kernel import CoordinateKernel
from .deprecations import warn_rescue_homopolymer_deprecated
from .io.atomic import atomic_path, commit_partial, discard_partial, partial_path
from .io.input import MafReader, VariantReader, VcfReader, variant_format
from .io.output import MafWriter, VcfWriter, build_identity, declared_contigs
from .models.core import GbcmsBaseConfig, OutputFormat, Variant, VariantType
from .qc_summary import QcSummary, Skipped, log_qc_summary, summarize_output
from .rescue_audit import (
    MNP_RESCUE_ELIGIBLE,
    OUTCOME_HAPLOTYPE_CONFIRMED,
    OUTCOME_NO_IMPROVEMENT,
    OUTCOME_REF_VALIDATION_FAILED,
    OUTCOME_RESCUED,
    OUTCOME_SKIPPED_GROUPED,
    format_rescue_audit,
)

_gbcms_rs = None


def _get_rs():
    """Lazy-import the Rust extension to avoid circular import with __init__.py."""
    global _gbcms_rs
    if _gbcms_rs is None:
        from gbcms import _rs

        _gbcms_rs = _rs
    return _gbcms_rs


logger = logging.getLogger(__name__)

# Status reason for a row whose homopolymer-decomposed allele won the dual-count.
DECOMP_REASON = "WARN_HOMOPOLYMER_DECOMP"

__all__ = ["Pipeline"]


def _zero_counts():
    """Create a zero-count object mirroring BaseCounts for variants with no BAM coverage.

    All standard count fields default to 0; mFSD KS/LLR/delta/mean fields default to
    float('nan') since 0.0 would be scientifically misleading when the class is empty.
    Formatted as 'NA' in MAF output and '.' in VCF INFO via the _fmt/_fmt_vcf helpers.

    Note: ref_sizes/alt_sizes are NOT included — those are internal Rust fields written
    directly to Parquet by write_fsd_parquet() and never exposed to Python via PyO3.
    """
    _nan = float("nan")
    return types.SimpleNamespace(
        # Standard depth / allele counts
        dp=0,
        rd=0,
        ad=0,
        dp_fwd=0,
        rd_fwd=0,
        ad_fwd=0,
        dp_rev=0,
        rd_rev=0,
        ad_rev=0,
        dpf=0,
        rdf=0,
        adf=0,
        rdf_fwd=0,
        rdf_rev=0,
        adf_fwd=0,
        adf_rev=0,
        sb_pval=1.0,
        sb_or=1.0,
        fsb_pval=1.0,
        fsb_or=1.0,
        used_decomposed=False,
        # mFSD — raw counts
        mfsd_ref_count=0,
        mfsd_alt_count=0,
        mfsd_nonref_count=0,
        mfsd_n_count=0,
        # mFSD — mean sizes (NaN when class is empty)
        mfsd_ref_mean=_nan,
        mfsd_alt_mean=_nan,
        mfsd_nonref_mean=_nan,
        mfsd_n_mean=_nan,
        # mFSD — LLR (NaN when class is empty)
        mfsd_alt_llr=_nan,
        mfsd_ref_llr=_nan,
        # mFSD — pairwise KS triads (NaN when either class < MIN_FOR_KS=5)
        mfsd_delta_alt_ref=_nan,
        mfsd_ks_alt_ref=_nan,
        mfsd_pval_alt_ref=_nan,
        mfsd_delta_alt_nonref=_nan,
        mfsd_ks_alt_nonref=_nan,
        mfsd_pval_alt_nonref=_nan,
        mfsd_delta_ref_nonref=_nan,
        mfsd_ks_ref_nonref=_nan,
        mfsd_pval_ref_nonref=_nan,
        mfsd_delta_alt_n=_nan,
        mfsd_ks_alt_n=_nan,
        mfsd_pval_alt_n=_nan,
        mfsd_delta_ref_n=_nan,
        mfsd_ks_ref_n=_nan,
        mfsd_pval_ref_n=_nan,
        mfsd_delta_nonref_n=_nan,
        mfsd_ks_nonref_n=_nan,
        mfsd_pval_nonref_n=_nan,
        # Universal additions (both modes)
        mq0_count=0,
        alt_dist_end_median=_nan,
        ref_dist_end_median=_nan,
        # Decomposed ALT counting (invariant: any_alt = ad + partial_alt)
        any_alt=0,
        partial_alt=0,
        mnp_confirmed_alt=0,
        # N-base diagnostic (duplex masking QC)
        n_count=0,
        # RNA-specific (zeroed in DNA mode)
        sense_depth=0,
        antisense_depth=0,
        sense_strand_alt_count=0,
        antisense_strand_alt_count=0,
        rna_editing_site_overlap=False,
        splice_spanning_count=0,
        # mFSD — BH-corrected q-value and nucleosomal fractions (NaN like the
        # other continuous mFSD stats: 0.0 would read as a computed value)
        mfsd_qval_alt_ref=_nan,
        mfsd_sub_nuc_ref_frac=_nan,
        mfsd_sub_nuc_alt_frac=_nan,
        mfsd_sub_nuc_enrichment=_nan,
        mfsd_mono_nuc_ref_frac=_nan,
        mfsd_mono_nuc_alt_frac=_nan,
        # RNA+GTF annotation columns, mirroring what a counted variant the
        # annotator never touched would carry. ASJD p/q use the
        # not-applicable sentinel 1.0 (AsjdResult::empty): the writers render
        # values < 1.0 in scientific notation, so 0.0 would read as maximal
        # significance for a variant that was never counted.
        exon_boundary_dist=None,
        transcript_read_counts="",
        transcript_fragment_counts="",
        asjd_flag=False,
        asjd_pval=1.0,
        asjd_qval=1.0,
        asjd_ref_junction="",
        asjd_alt_junction="",
        asjd_ref_motif="",
        asjd_alt_motif="",
        asjd_ref_known=False,
        asjd_alt_known=False,
        asjd_n_ref_junc=0,
        asjd_n_alt_junc=0,
        asjd_n_ref_total=0,
        asjd_n_alt_total=0,
        asjd_diagnostic="",
    )


def run_implications(cfg: Any) -> list[str]:
    """What the options set for a run imply for its counts or columns, one line
    each, for those that depart from the mode's defaults (an RNA run's defaults
    are RNA's: BAQ on, strandedness enforced, MAPQ 1)."""
    out = []
    default = type(cfg).model_construct()
    f, d, q, o = cfg.filters, default.filters, cfg.quality, cfg.output
    filter_effects = {
        "duplicates": (False, "duplicate reads are counted (flag 0x400)"),
        "secondary": (False, "secondary alignments join fragment evidence (never read counts)"),
        "supplementary": (
            False,
            "supplementary alignments join fragment evidence (never read counts)",
        ),
        "qc_failed": (False, "QC-failed reads are counted (flag 0x200)"),
        "improper_pair": (True, "reads not flagged as a proper pair are dropped"),
        "indel": (True, "reads with any CIGAR insertion or deletion are dropped"),
    }
    for flag, (value, what) in filter_effects.items():
        if getattr(f, flag) == value and getattr(d, flag) != value:
            name = flag.replace("_", "-")
            out.append(f"--{'' if value else 'no-'}filter-{name}: {what}")
    if q.min_mapping_quality == 0:
        out.append("--min-mapq 0: multi-mapped reads (MAPQ 0) are counted")
    if cfg.apply_baq != default.apply_baq:
        out.append(
            "--apply-baq: base qualities near indels are capped (BAQ) before --min-baseq"
            if cfg.apply_baq
            else "--no-apply-baq: base qualities near indels are not capped (BAQ off)"
        )
    if cfg.umi_tag:
        out.append(
            f"--umi-tag {cfg.umi_tag}: fragments are grouped by the {cfg.umi_tag} tag "
            "(by read name where a read lacks it)"
        )
    # --rescue-mnp has its own WARNING at run start (rescued rows' counts).
    if o.mfsd:
        added = len(MafWriter.column_names(mfsd=True)) - len(MafWriter.column_names())
        out.append(f"--mfsd adds {added} fragment-size (mFSD) columns")
    if cfg.show_normalization:
        out.append("--show-normalization adds the norm_* columns")
    if o.observations_parquet:
        out.append("--observations-parquet writes one Parquet row per molecule and variant")
    if cfg.mode == "rna":
        if getattr(cfg, "library_type", "capture") == "amplicon":
            out.append(
                "--library-type amplicon: each read is its own fragment (fragment counts "
                "approximate read counts) and strandedness is not enforced"
            )
        elif not getattr(cfg, "enforce_strandedness", True):
            out.append("--no-enforce-strandedness: antisense reads are counted")
        stranded = getattr(cfg, "strandedness", "reverse")
        if stranded != getattr(default, "strandedness", "reverse"):
            out.append(
                "--strandedness unstranded: no read is filtered by strand"
                if stranded == "unstranded"
                else f"--strandedness {stranded}: a read's orientation maps to its transcript "
                "strand the other way round"
            )
        if getattr(cfg, "gtf", None):
            out.append("--gtf adds the exon-distance, per-transcript and ASJD columns")
        if getattr(cfg, "rna_editing_db", None):
            out.append("--rna-editing-db adds the rna_editing_site flag")
    return out


#: The first records of a BAM read for its run-start facts.
BAM_SAMPLE_RECORDS = 20_000
# Sampled base qualities are tallied this many bytes at a time, so memory stays bounded for
# long reads (20,000 records of 20 kb would otherwise hold 400 MB of qualities).
BAM_QUAL_CHUNK = 1 << 20
#: --min-baseq removing more than this share of sampled bases warns. At the
#: default (Q20) 10 real BAMs lost 0.8-2.1%; a threshold between quality bins
#: lost 4-12% (RNA at Q25, IMPACT at Q30), and nearly all at Q40 on IMPACT.
MIN_BASEQ_LOSS_WARN = 0.10
#: Hard-clipped primary alignments above this share warn (none in 10 real BAMs).
HARD_CLIP_WARN = 0.01


def log_bam_properties(
    label: str, bam_path: Path, *, min_baseq: int, reference: Any = None
) -> None:
    """One INFO line of facts from a BAM's header and first records, and a
    WARNING for each property that changes how its counts read: --min-baseq
    removing more than 10% of sampled bases, ALT contigs in the header, or more
    than 1% hard-clipped primary alignments. Unmarked duplicates are only a fact:
    consensus and RNA BAMs legitimately carry none."""
    try:
        _log_bam_properties(label, bam_path, min_baseq=min_baseq, reference=reference)
    except Exception as exc:  # noqa: BLE001 — facts only; counting handles the BAM
        logger.info("BAM %s: run-start properties not read (%s); counting proceeds", label, exc)


def _tally_qualities(buf: bytearray, quals: dict[int, int]) -> None:
    """Add the count of each base-quality value in `buf` to `quals`: one count per value
    present, at C speed (a Counter over every byte was the slow part). The same tallies."""
    for v in set(buf):
        quals[v] = quals.get(v, 0) + buf.count(v)


def _log_bam_properties(label: str, bam_path: Path, *, min_baseq: int, reference: Any) -> None:
    import pysam

    fh = pysam.AlignmentFile(
        str(bam_path), reference_filename=str(reference) if reference else None
    )
    with fh:
        names = [sq.get("SN", "") for sq in fh.header.to_dict().get("SQ", [])]
        alts = [n for n in names if n.endswith("_alt") or n.startswith("HLA-")]
        records = dups = primaries = hard = 0
        quals: dict[int, int] = {}
        qbuf = bytearray()  # the sampled base qualities not yet tallied, one byte each
        for i, r in enumerate(fh):
            if i >= BAM_SAMPLE_RECORDS:
                break
            records += 1
            dups += bool(r.flag & 0x400)
            if r.flag & 0x904:
                continue
            primaries += 1
            if r.cigartuples and any(op == 5 for op, _ in r.cigartuples):
                hard += 1
            q = r.query_qualities
            if q is not None:
                qbuf += q
                if len(qbuf) >= BAM_QUAL_CHUNK:
                    _tally_qualities(qbuf, quals)
                    qbuf.clear()
        _tally_qualities(qbuf, quals)
    quals = dict(sorted(quals.items()))
    bases = sum(quals.values())
    below = sum(n for v, n in quals.items() if v < min_baseq) / bases if bases else 0.0
    alphabet = sorted(quals)
    bq = (
        f"{len(alphabet)} value{'' if len(alphabet) == 1 else 's'}"
        + (f" ({alphabet[0]}-{alphabet[-1]})" if alphabet else "")
        + (" (binned)" if 0 < len(alphabet) <= 8 else "")
    )
    clipped = hard / primaries if primaries else 0.0
    logger.info(
        "BAM %s: first %d records: duplicates flagged %.1f%%; base qualities %s; bases "
        "below --min-baseq %d: %.1f%%; ALT contigs %d; hard-clipped primaries %.1f%%",
        label,
        records,
        100 * dups / records if records else 0.0,
        bq,
        min_baseq,
        100 * below,
        len(alts),
        100 * clipped,
    )
    if below > MIN_BASEQ_LOSS_WARN:
        logger.warning(
            "BAM %s: --min-baseq %d removes %.1f%% of sampled bases (base qualities %s): "
            "counts lose that evidence; check the threshold against the BAM's quality values",
            label,
            min_baseq,
            100 * below,
            bq,
        )
    if alts:
        logger.warning(
            "BAM %s: the header has %d ALT contig(s) (e.g. %s): without ALT-aware alignment, "
            "reads where ALT haplotypes exist get low MAPQ and --min-mapq drops them",
            label,
            len(alts),
            alts[0],
        )
    if clipped > HARD_CLIP_WARN:
        logger.warning(
            "BAM %s: %.1f%% of sampled primary alignments are hard-clipped: their clipped "
            "bases are not in the BAM, so evidence in them cannot be read",
            label,
            100 * clipped,
        )


def read_variant_file(path: Path) -> list[Variant]:
    """Read raw variants from a ``.vcf``/``.vcf.gz``/``.vcf.bgz``/``.maf`` file.

    Format is selected by extension. This is the pre-normalization read, so no
    reference is required.
    """
    reader: VariantReader = MafReader(path) if variant_format(path) == "maf" else VcfReader(path)
    variants = list(reader)
    if hasattr(reader, "close"):
        reader.close()
    return variants


def _is_mnp(ref_allele: str, alt_allele: str) -> bool:
    """Same-length multi-base substitution — what the engine dispatches to check_mnp."""
    return len(ref_allele) == len(alt_allele) > 1


def _mnp_discriminating_positions(variant: Any) -> list[tuple[int, str, str]]:
    """``(0-based pos, REF base, ALT base)`` for each MNP offset where REF and ALT differ."""
    return [
        (variant.pos + offset, ref_base, alt_base)
        for offset, (ref_base, alt_base) in enumerate(
            zip(variant.ref_allele, variant.alt_allele, strict=True)
        )
        if ref_base != alt_base
    ]


def _resolve_mnp_rescue(
    original_ad: int, component_ads: list[int | None]
) -> tuple[str, int | None]:
    """Decide a rescue candidate's outcome from its components' ALT counts.

    ``component_ads`` holds, per discriminating position, the synthetic SNV's
    ``ad`` — or ``None`` where that SNV failed REF validation and was not counted.

    Returns ``(outcome, index of the adopted component)``:
      - ``rescued``: the best component (highest ad; leftmost on ties) beats
        the haplotype's ``ad``.
      - ``no_improvement``: no counted component beats ``ad``. The partial
        evidence was not component carriers — e.g. reads with an indel inside
        the block, which the complex path counts as REF with nearby-indel
        evidence (``partial_alt``) and no single-base count calls ALT. The
        row correctly keeps the MNP's counts.
      - ``ref_validation_failed``: no component SNV survived preparation. The
        MNP itself passed REF validation, so the caller logs this as an anomaly.
    """
    counted = [(ad, idx) for idx, ad in enumerate(component_ads) if ad is not None]
    if not counted:
        return OUTCOME_REF_VALIDATION_FAILED, None
    best_ad, best_idx = max(counted, key=lambda pair: (pair[0], -pair[1]))
    if best_ad <= original_ad:
        return OUTCOME_NO_IMPROVEMENT, None
    return OUTCOME_RESCUED, best_idx


def _naming_difference(variants: list[Variant], other_names: list[str]) -> tuple[str, str] | None:
    """The first ``(input name, other name)`` pair naming the same contig
    differently, or None when the variant file's naming matches."""
    key = CoordinateKernel.contig_key
    other = {key(n): n for n in other_names}
    for v in variants:
        name = other.get(key(v.output_chrom))
        if name is not None and name != v.output_chrom:
            return v.output_chrom, name
    return None


def _allele_key(variant: Any) -> tuple[str, int, str, str]:
    """A prepared variant's allele: rows equal here are one allele given twice."""
    return (variant.chrom, variant.pos, variant.ref_allele.upper(), variant.alt_allele.upper())


def duplicate_alleles(prepared: Any, valid_indices: list[int]) -> list[list[int]]:
    """Groups (two or more, in input order) of valid rows that preparation made one
    allele, such as an insertion of a repeat unit written at either end of the repeat.
    Each such row is counted in full and is never another's sibling."""
    by_allele: dict[tuple[str, int, str, str], list[int]] = {}
    for i in valid_indices:
        by_allele.setdefault(_allele_key(prepared[i].variant), []).append(i)
    return [rows for rows in by_allele.values() if len(rows) > 1]


def sibling_lists(prepared: Any, valid_indices: list[int]) -> list[list]:
    """For each valid row (in ``valid_indices`` order), the other alleles of its
    co-annotated group, one variant per allele. A row given twice (one allele written
    two ways, as a repeat unit inserted at either end of the repeat, or the same row
    given verbatim) is not its own competitor: each twin would fit a carrier exactly
    as the row does, and the guard calls such a read neither row's. Twins are left
    out, so each row counts every carrier."""
    keys = {i: _allele_key(prepared[i].variant) for i in valid_indices}
    groups: dict[int, list[int]] = {}
    for i in valid_indices:
        group = prepared[i].multi_allelic_group
        if group is not None:
            groups.setdefault(group, []).append(i)
    out: list[list] = []
    for i in valid_indices:
        group = prepared[i].multi_allelic_group
        seen, siblings = {keys[i]}, []
        for j in groups.get(group, []) if group is not None else []:
            if keys[j] not in seen:
                seen.add(keys[j])
                siblings.append(prepared[j].variant)
        out.append(siblings)
    return out


@contextmanager
def _redrawn(progress: Progress) -> Iterator[None]:
    """Redraw ``progress`` 10 times a second, as Rich's own auto-refresh does, and wait for the
    thread that does it before the block ends.

    Rich tells its refresh thread to stop but does not wait for it. It is a daemon thread, and one
    that wakes while Python shuts down can crash it: the run then exits with a segfault although
    its output is written. This thread is a daemon too, so a second Ctrl-C that cuts the wait
    short cannot leave the program hanging.
    """
    done = threading.Event()

    def redraw() -> None:
        while not done.wait(0.1):
            progress.refresh()

    thread = threading.Thread(target=redraw, name="gbcms-progress", daemon=True)
    try:
        thread.start()
        yield
    finally:
        done.set()
        # Not alive: nothing to wait for. (If Ctrl-C cut start() short, the thread finds ``done``
        # set when it runs.)
        if thread.is_alive():
            thread.join()


class Pipeline:
    """Main pipeline for processing BAM files and counting bases at variant positions."""

    def __init__(self, config: GbcmsBaseConfig):
        """
        Initialize the pipeline.

        Args:
            config: Configuration object with input/output paths and filter settings.
        """
        self.config = config
        if config.rescue_homopolymer:
            warn_rescue_homopolymer_deprecated()
        self.console = Console()
        self._stats: dict[str, int | float] = {
            "samples_processed": 0,
            "total_variants": 0,
            "total_time": 0.0,
        }
        self._failed_samples: list[dict[str, str]] = []
        self._reference_contigs: list[tuple[str, int]] = []
        self._declared_contigs: list[tuple[str, int | None]] = []
        self._logged_naming: set[tuple[str, str]] = set()
        # One QC tally per written sample, for the end-of-run summary.
        self._qc_summaries: list[QcSummary] = []
        # Samples whose output could not be read for it: named in the summary, not dropped.
        self._qc_skipped: list[Skipped] = []

    def _log_naming_difference(
        self, variants: list[Variant], other_names: list[str], other: str
    ) -> None:
        """INFO once per distinct naming pair per run when the variant file names
        contigs differently from the reference or a BAM (e.g. ``chr1`` vs ``1``).
        Counting reconciles the two; this makes the reconciliation visible."""
        pair = _naming_difference(variants, other_names)
        if pair is None or pair in self._logged_naming:
            return
        self._logged_naming.add(pair)
        logger.info(
            "Variant file and %s use different contig naming ('%s' vs '%s'): counting "
            "reconciles them, and the output keeps the variant file's naming",
            other,
            pair[0],
            pair[1],
        )

    def run(self) -> dict:
        """
        Execute the pipeline.

        Returns:
            Dictionary with processing statistics.
        """
        start_time = time.perf_counter()
        logger.info("Starting gbcms pipeline")
        logger.info("Output directory: %s", self.config.output.directory)

        self._log_run_settings()
        if self.config.rescue_mnp:
            logger.warning(
                "MNP rescue enabled (--rescue-mnp, threshold=%.2f): rescued rows report a "
                "component SNV's counts under the MNP's coordinates — each is flagged "
                "RESCUED_COMPONENT(...) in gbcms_diagnostic and explained in gbcms_rescue",
                self.config.rescue_mnp_threshold,
            )

        # 1. Load Variants (raw MAF/VCF coords)
        logger.debug("Loading variants from %s", self.config.variant_file)
        variants = self._load_variants()
        logger.info("Loaded %d variants", len(variants))
        self._reference_contigs = self._load_contigs_from_fai()
        self._log_naming_difference(
            variants, [name for name, _ in self._reference_contigs], "reference"
        )
        self._declared_contigs = declared_contigs(self._reference_contigs, variants)

        if not variants:
            logger.error("No variants found. Exiting.")
            return self._stats

        # 2. Prepare variants: MAF anchor → validate REF → left-align → ref_context
        #    This replaces the old _validate_variants() + manual ref_context fetch.
        is_maf = variant_format(self.config.variant_file) == "maf"
        rs_input = [
            _get_rs().Variant(
                v.chrom,
                v.pos,
                v.ref,
                v.alt,
                v.variant_type.value,
            )
            for v in variants
        ]
        prepared = _get_rs().prepare_variants(
            rs_input,
            str(self.config.reference_fasta),
            self.config.quality.context_padding,
            is_maf,
            self.config.threads,
            self.config.quality.adaptive_context,
            False,  # the homopolymer twin is never built; --rescue-homopolymer is ignored
            read_judge=self.config.alignment.read_judge,
        )

        # Split into valid (for counting) and all (for output)
        valid_indices = [i for i, p in enumerate(prepared) if p.gbcms_status == "PASS"]
        rs_variants = [prepared[i].variant for i in valid_indices]

        # Log validation results
        n_invalid = len(prepared) - len(valid_indices)
        logger.info(
            "Variant preparation: %d valid, %d rejected (%d total)",
            len(valid_indices),
            n_invalid,
            len(prepared),
        )
        invalid = [p for p in prepared if p.gbcms_status != "PASS"]
        for p in invalid[:5]:
            logger.warning(
                "Rejected variant: %s:%d %s>%s — %s (%s)",
                p.variant.chrom,
                p.original_pos + 1,
                p.original_ref,
                p.original_alt,
                p.gbcms_status,
                p.gbcms_status_reason or "no reason",
            )
        if len(invalid) > 5:
            logger.warning("... and %d more rejected variants", len(invalid) - 5)

        # One allele on several rows: given verbatim (a cohort MAF listing a recurrent
        # variant once per sample) it is noted; written two ways, it may be an input
        # error, so it warns. Either way each row counts every carrier.
        def _row(i: int) -> str:
            p = prepared[i]
            return (
                f"{variants[i].output_chrom}:{p.original_pos + 1} {p.original_ref}>{p.original_alt}"
            )

        verbatim: list[list[int]] = []
        two_ways: list[list[int]] = []
        for rows in duplicate_alleles(prepared, valid_indices):
            (verbatim if len({_row(i) for i in rows}) == 1 else two_ways).append(rows)
        if verbatim:
            logger.info(
                "%d allele(s) given verbatim on more than one row (e.g. %s, %d rows); "
                "each row counts every carrier, none as another's sibling",
                len(verbatim),
                _row(verbatim[0][0]),
                len(verbatim[0]),
            )
        for rows in two_ways[:5]:
            v = prepared[rows[0]].variant
            logger.warning(
                "One allele given %d ways: %s are %s:%d %s>%s after normalization; "
                "each row counts every carrier, none as another's sibling",
                len(rows),
                ", ".join(_row(i) for i in rows),
                variants[rows[0]].output_chrom,
                v.pos + 1,
                v.ref_allele,
                v.alt_allele,
            )
        if len(two_ways) > 5:
            logger.warning("... and %d more alleles given more than one way", len(two_ways) - 5)

        # Log variant type breakdown for transparency. MNPs (same-length
        # multi-base substitutions) are dispatched by allele lengths in the Rust
        # engine: a per-position quality gate, or the exact-carrier rule for a
        # read with an indel or clip at the block.
        type_counts: dict[str, int] = {}
        mnp_count = 0
        for p in prepared:
            v = p.variant
            ref_len = len(v.ref_allele)
            alt_len = len(v.alt_allele)
            if ref_len == 1 and alt_len == 1:
                vtype = "SNP"
            elif _is_mnp(v.ref_allele, v.alt_allele):
                subtypes = {2: "DNP", 3: "TNP"}
                vtype = subtypes.get(ref_len, f"ONP({ref_len}bp)")
                mnp_count += 1
            elif ref_len > alt_len:
                vtype = "DEL"
            elif alt_len > ref_len:
                vtype = "INS"
            else:
                vtype = "COMPLEX"
            type_counts[vtype] = type_counts.get(vtype, 0) + 1
        type_str = ", ".join(f"{k}={v}" for k, v in sorted(type_counts.items()))
        logger.info("Variant types: %s", type_str)
        if mnp_count > 0:
            logger.info(
                "MNP counting: %d MNPs use a per-position quality gate over their "
                "discriminating bases; reads with an indel or clip at the block are "
                "judged by the exact-carrier rule",
                mnp_count,
            )

        # Log normalization changes
        n_anchor = sum(1 for p in prepared if p.was_anchor_resolved)
        n_left = sum(1 for p in prepared if p.was_left_aligned)
        n_total = sum(1 for p in prepared if p.was_normalized)
        if n_total > 0:
            logger.info(
                "Normalized %d variants (%d anchor-resolved, %d left-aligned)",
                n_total,
                n_anchor,
                n_left,
            )

        if not rs_variants:
            # Every variant was rejected during preparation (verdict FAIL, e.g. a contig
            # mismatch → reason FETCH_FAILED, or EMPTY_ALLELE). This is NOT an empty variant
            # file (that returns earlier, before any variant exists) — the variants are real,
            # so we still fall through and write them per sample with their FAIL verdict + reason
            # in the `gbcms_status` column and zero counts, rather than silently emitting
            # no output. The run is not a failure (no sample raised); it exits 0.
            logger.warning(
                "No variants passed preparation (%d rejected); writing them with their "
                "FAIL_* status and zero counts so the reasons are in the output, not just the log.",
                len(prepared),
            )

        self._stats["total_variants"] = len(variants)
        self._stats["valid_variants"] = len(valid_indices)
        self._stats["mnp_variants"] = mnp_count

        # 3. Process Each Sample
        self.config.output.directory.mkdir(parents=True, exist_ok=True)
        samples = list(self.config.bam_files.items())

        progress = Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            BarColumn(),
            TaskProgressColumn(),
            TimeRemainingColumn(),
            console=self.console,
            auto_refresh=False,
        )
        with progress, _redrawn(progress):
            task = progress.add_task("[cyan]Processing samples...", total=len(samples))

            for sample_name, bam_path in samples:
                progress.update(task, description=f"[cyan]Processing {sample_name}...")
                self._process_sample(
                    sample_name,
                    bam_path,
                    variants,
                    rs_variants,
                    prepared,
                    valid_indices,
                )
                progress.advance(task)

        # Calculate total time
        self._stats["total_time"] = time.perf_counter() - start_time

        # Log summary including failures
        if self._failed_samples:
            logger.error(
                "Pipeline completed with %d sample failure(s): %s",
                len(self._failed_samples),
                ", ".join(f"{s['name']} ({s['error']})" for s in self._failed_samples),
            )
        logger.info(
            "Pipeline completed: %d samples processed, %d failed, %.2fs",
            self._stats["samples_processed"],
            len(self._failed_samples),
            self._stats["total_time"],
        )
        # Last in the log: which flags fired, which rows need a look, what to do.
        # A sample that failed has no output to check; one whose output could not be read was
        # not checked either. Both are named, so the check never reads as complete.
        not_checked = [
            *self._qc_skipped,
            *(Skipped(f["name"], f"counting failed ({f['error']})") for f in self._failed_samples),
        ]
        log_qc_summary(self._qc_summaries, not_checked)

        # Include failed_samples in returned stats for callers
        return {**self._stats, "failed_samples": self._failed_samples}

    def _log_run_settings(self) -> None:
        """One INFO block with every resolved option, grouped as the config is,
        then what each count- or column-changing option set for this run implies.
        Generated from the config model, so a new option is listed without edits
        here."""
        cfg = self.config
        dumped = cfg.model_dump(exclude={"command_line"})
        lines = [f"Run settings ({build_identity()}):"]
        top = []
        for name, value in dumped.items():
            if isinstance(value, dict) and name != "bam_files":
                inner = ", ".join(f"{k}={v}" for k, v in value.items())
                lines.append(f"  {name}: {inner}")
            elif name == "bam_files":
                top.append(f"bam_files={', '.join(value)}")
            else:
                top.append(f"{name}={value}")
        lines.insert(1, "  run: " + ", ".join(top))
        lines += [f"  implies: {x}" for x in run_implications(cfg)]
        logger.info("\n".join(lines))

    def _process_sample(
        self,
        sample_name: str,
        bam_path: Path,
        variants: list[Variant],
        rs_variants: list,
        prepared: list,
        valid_indices: list[int],
    ) -> None:
        """
        Process a single sample.

        Args:
            sample_name: Name of the sample.
            bam_path: Path to BAM file.
            variants: List of all input variants (for output).
            rs_variants: List of valid Rust variant objects (for counting).
            prepared: Full list of PreparedVariant objects.
            valid_indices: Indices of valid variants in the prepared list.
        """
        sample_start = time.perf_counter()
        logger.debug("Processing sample: %s (%s)", sample_name, bam_path)

        # Validate BAM Header
        if not self._validate_bam_header(bam_path, variants):
            logger.warning(
                "BAM %s may not contain variant chromosomes. Proceeding anyway.",
                sample_name,
            )
        log_bam_properties(
            sample_name,
            bam_path,
            min_baseq=self.config.quality.min_base_quality,
            reference=self.config.reference_fasta,
        )

        try:
            # Run Rust Engine (only on valid variants)
            # The homopolymer twin, dual-counted only on request: prep builds it
            # only with --rescue-homopolymer, so by default the row counts the
            # given allele.
            decomposed = [prepared[i].decomposed_variant for i in valid_indices]

            # Each row's co-annotated other alleles, against which the Rust-side
            # guards and Phase 3 weigh its reads (the full classification pipeline,
            # check_allele_with_qual, for indels/complex/MNPs, not just SNPs).
            sibling_variants = sibling_lists(prepared, valid_indices)

            rust_start = time.perf_counter()
            if self.config.alignment.backend != "sw":
                logger.info("Using alignment backend: %s", self.config.alignment.backend)
            # One pass either way: when observations are requested, the same core also
            # writes the per-molecule rows straight to Parquet from Rust, so counts are
            # identical and the rows never cross the FFI boundary (flat memory at panel
            # scale). Mirrors how --mfsd-parquet delegates to the native writer.
            # Written through a temp file renamed once counting succeeds, so a
            # failed run leaves no partial Parquet.
            _obs_path: str | None = None
            _obs_final = self._output_file(sample_name, "observations.parquet")
            if self.config.output.observations_parquet:
                _obs_path = str(partial_path(_obs_final))
            _count_fn = (
                _get_rs().count_bam_binned_observations if _obs_path else _get_rs().count_bam_binned
            )
            try:
                _result = _count_fn(
                    str(bam_path),
                    rs_variants,
                    decomposed,
                    sibling_variants=sibling_variants,
                    **self._engine_kwargs(),
                    **({"observations_path": _obs_path} if _obs_path else {}),
                )
            except BaseException:
                if _obs_path:
                    discard_partial(_obs_final)
                raise

            # The observations entry point returns (counts, rows); rows are empty because
            # they were written to Parquet. Counts are the same either way.
            counts_list = _result[0] if _obs_path else _result

            rust_time = time.perf_counter() - rust_start
            logger.debug("Rust count_bam_binned completed in %.3fs", rust_time)

            # WARN_HOMOPOLYMER_DECOMP where this sample's decomposed allele won.
            # `prepared` is shared by every sample of a run, so the flag is re-derived
            # per sample (a previous sample's flag is dropped first); co-occurring
            # reasons (WARN_REF_CORRECTED, MULTI_ALLELIC) survive. The verdict stays
            # PASS. Reasons are '|'-separated.
            for idx, counts in zip(valid_indices, counts_list, strict=True):
                pv = prepared[idx]
                reasons = [r for r in pv.gbcms_status_reason.split("|") if r and r != DECOMP_REASON]
                if counts.used_decomposed:
                    reasons.append(DECOMP_REASON)
                pv.gbcms_status_reason = "|".join(reasons)

            # Merge counts back into full variant list
            # Valid variants get real counts; rejected variants get zero counts.
            full_counts = self._merge_counts(prepared, counts_list, valid_indices)

            # Post-counting: compute diagnostic flags (gbcms_diagnostic)
            self._compute_diagnostics(prepared, full_counts)

            # Post-counting: MNP rescue pass (optional, --rescue-mnp)
            if self.config.rescue_mnp:
                self._rescue_mnp_pass(prepared, full_counts, variants, bam_path, sample_name)

            # Write Output (all variants, including rejected with zero counts)
            self._write_output(sample_name, variants, full_counts, prepared)
            # The observations Parquet goes into place only once the MAF/VCF did,
            # so a failed run never pairs new observations with a missing output.
            if _obs_path:
                commit_partial(_obs_final)
                logger.info("Wrote per-molecule observations → %s", _obs_final)
            self._tally_qc(sample_name)
            self._stats["samples_processed"] += 1

            sample_time = time.perf_counter() - sample_start
            logger.debug("Sample %s completed in %.3fs", sample_name, sample_time)

        except Exception as e:
            discard_partial(self._output_file(sample_name, "observations.parquet"))
            # logger.exception captures the traceback; the stored message
            # names the exception class because str(e) alone can be a bare
            # dictionary key (KeyError) or even empty.
            logger.exception("Error processing sample %s", sample_name)
            self._failed_samples.append({"name": sample_name, "error": f"{type(e).__name__}: {e}"})

    def _tally_qc(self, sample_name: str) -> None:
        """Tally the QC flags of the sample's written output for the end-of-run
        summary. It reads the output and writes nothing, so counts, columns and rows
        are as written; a failure to read it is logged and never fails the run."""
        ext = "vcf" if self.config.output.format == OutputFormat.VCF else "maf"
        try:
            self._qc_summaries.append(
                summarize_output(self._output_file(sample_name, ext), sample_name, ext)
            )
        except Exception as exc:
            self._qc_skipped.append(Skipped(sample_name, f"{type(exc).__name__}: {exc}"))
            logger.warning(
                "QC summary skipped for sample %s (%s: %s); the output is unaffected",
                sample_name,
                type(exc).__name__,
                exc,
            )

    def _engine_kwargs(self) -> dict[str, Any]:
        """Counting-engine settings shared by every ``count_bam_binned`` call for a sample.

        The main count and the MNP rescue's component re-count must classify
        reads identically, so both take their settings from here.
        """
        align_cfg = self.config.alignment
        return {
            "min_mapq": self.config.quality.min_mapping_quality,
            "min_baseq": self.config.quality.min_base_quality,
            "filter_duplicates": self.config.filters.duplicates,
            "filter_secondary": self.config.filters.secondary,
            "filter_supplementary": self.config.filters.supplementary,
            "filter_qc_failed": self.config.filters.qc_failed,
            "filter_improper_pair": self.config.filters.improper_pair,
            "filter_indel": self.config.filters.indel,
            "threads": self.config.threads,
            "fragment_qual_threshold": self.config.quality.fragment_qual_threshold,
            "alignment_backend": align_cfg.backend,
            "read_judge": align_cfg.read_judge,
            "hmm_llr_threshold": align_cfg.hmm_llr_threshold,
            "hmm_gap_open": align_cfg.hmm_gap_open,
            "hmm_gap_extend": align_cfg.hmm_gap_extend,
            "hmm_gap_open_repeat": align_cfg.hmm_gap_open_repeat,
            "hmm_gap_extend_repeat": align_cfg.hmm_gap_extend_repeat,
            "apply_baq": self.config.apply_baq,
            "umi_tag": self.config.umi_tag,
            "mode": self.config.mode,
            "enforce_strandedness": getattr(self.config, "enforce_strandedness", False),
            "strandedness": getattr(self.config, "strandedness", "reverse"),
            "mfsd": self.config.output.mfsd,
            "rna_editing_db": (
                str(self.config.rna_editing_db)  # type: ignore[attr-defined]
                if getattr(self.config, "rna_editing_db", None)
                else None
            ),
            "gtf_path": (
                str(self.config.gtf)  # type: ignore[attr-defined]
                if getattr(self.config, "gtf", None)
                else None
            ),
            "reference_fasta": str(self.config.reference_fasta),
            "library_type": getattr(self.config, "library_type", "capture"),
        }

    @staticmethod
    def _merge_counts(
        prepared: list,
        counts_list: list,
        valid_indices: list[int],
    ) -> list:
        """Merge real counts for valid variants with zero counts for rejected ones.

        Returns a list with one BaseCounts per input variant (same order as prepared).
        """
        counts_by_idx: dict[int, object] = {}
        for offset, vi in enumerate(valid_indices):
            counts_by_idx[vi] = counts_list[offset]

        merged = []
        for i, _pv in enumerate(prepared):
            if i in counts_by_idx:
                merged.append(counts_by_idx[i])
            else:
                merged.append(_zero_counts())
        return merged

    def _compute_diagnostics(self, prepared: list, full_counts: list) -> None:
        """Populate gbcms_diagnostic (semicolon-separated) for every PASS variant.

        FAIL variants keep what preparation set (``REF_AT_OFFSET(k)`` on a
        ``REF_MISMATCH`` row, else empty). Logs the per-sample flag
        distribution. Flag definitions: :meth:`_diagnostic_flags`.
        """
        flag_counts: dict[str, int] = {}

        for pv, counts in zip(prepared, full_counts, strict=True):
            if pv.gbcms_status != "PASS":
                continue
            flags = self._diagnostic_flags(pv.variant, counts)
            pv.gbcms_diagnostic = ";".join(flags)
            for flag_name in flags:
                # Parametric flags (e.g. MNP_DISC_RATIO(2/5)) count under their base name
                base_flag = flag_name.split("(")[0]
                flag_counts[base_flag] = flag_counts.get(base_flag, 0) + 1

        if flag_counts:
            summary = ", ".join(f"{flag}={count}" for flag, count in sorted(flag_counts.items()))
            logger.info("Diagnostic flags: %s", summary)
        else:
            logger.debug("No diagnostic flags triggered")

    def _diagnostic_flags(self, variant: Any, counts: Any) -> list[str]:
        """Diagnostic flags for one counted PASS variant, in output order.

        Flags:
            ZERO_ALT: ad == 0 and variant was successfully counted.
            PARTIAL_DOMINANT: partial_alt > ad (more structural evidence
                than confirmed ALT calls). For pure indels partial_alt
                includes wrong-length evidence — reads whose CIGAR proves an
                indel of a DIFFERENT length in the same tract (a distinct
                slippage allele; at >=50bp deletion loci, a real different
                large event). A dominant partial count therefore usually
                means the locus carries a coexisting allele the annotation
                does not describe; per-read lengths are visible with --trace.
            MNP_DISC_RATIO(n/m): for MNPs (ref_len == alt_len > 1),
                always emitted showing discriminating position ratio.
            MNP_RESCUE_ELIGIBLE: disc/len ≤ rescue_mnp_threshold.
            HIGH_N_FRACTION(f): n_count / dp > 0.05 (duplex masking hotspot).
            NON_DISCRIMINATING_LOCUS: a sibling combination reconstructs the
                reference haplotype, so REF and ALT are sequence-indistinguishable
                and reads tie to NEITHER (explains a zeroed RD/AD at a covered locus).
            SPLICE_SKIP_DOMINANT(n): deletion-type locus where more reads
                asserted splicing over the deleted span (CIGAR N, excluded from
                DP as no-observation) than confirmed ALT. RNA aligners represent
                large deletions as splices (STAR: ≥ alignIntronMin, default
                21bp), so AD=0 here may mean carriers exist as junction reads.
            CLIP_CANDIDATES(n): insertion locus with no confirmed ALT where n
                (>= 2) reads carry a soft clip >= 8bp whose boundary lies within
                the insert's duplication reach — carriers the aligner may have
                represented as clips rather than I ops (inspect in IGV).
            OBSERVED_ALLELE(chrom:pos:REF>ALT:n/0): no read carries the given allele
                exactly, and n reads carry this one (canonical VCF form, 1-based
                POS): the input is likely mis-described.
            COEXISTING_ALLELE(chrom:pos:REF>ALT:n/m): the given allele is present
                (m reads carry it exactly), but n reads carry a different allele in
                the same stretch: a caveat for reading the VAF.
                Both are named when n >= 3, n > m, n is at least 5% of the scanned
                reads, and the allele is not already an input row. Counts stay the
                given allele's (count the given allele). At a deletion of 50 bp or
                more, each other unit count present at its breakpoint (listed, or
                spelled on 3 or more fragments) that takes ALT calls is named the same
                way, at the deletion's anchor: n fragments whose ALT call it takes, m
                that tell the given count from it (OBSERVED_ALLELE where m is 0). Under
                the sequence judge, a listed allele at the row's site (another input row
                over its bases) is named the same way where 3 or more reads the judge
                holds back fit it better than ALT and REF and they outnumber the row's
                ALT reads (no 5% share): n such reads, m the row's AD.
            SW_FALLBACK(n): under the PairHMM backend, n depth reads could not
                be evaluated by the pangenomic haplotype matrix (reference context
                missing — e.g. an indel near a contig end — or not containing the
                variant, or an ALT haplotype over 400bp);
                they were scored by Smith-Waterman where it can run, otherwise
                left NEITHER, so counts here came partly from a different scorer
                or are missing reads.
            POSSIBLE_MINORITY_HAPLOTYPE(chrom:pos:REF>ALT:c/n): a change at the base
                where the ALT's reads written without their gap show the ALT's own
                base, carried by c of the n reads placed apart from the event: too
                few (or in one pair orientation) for a haplotype's, so it was left
                unmasked; a minority haplotype carrying it would count ALT where its
                reads read as the ALT. Counts stand.
            MNV_SHARED(chrom:pos:REF>ALT:n/m): under the sequence judge (also at an SNV
                row routed to it under the rules), at a
                substitution (an SNV) with a co-listed row holding its change (an MNV
                containing it): n of the row's m ALT reads spell that MNV whole. Those
                carriers count at both rows (a read carrying the SNV's base is its ALT,
                whatever else is listed), so one molecule can enter both rows' AD and
                mFSD size distributions. One flag per such MNV. Counts stand.
            INDEL_SHARED(chrom:pos:REF>ALT:n/m): under the sequence judge (also at a routed
                SNV row), at a row with
                a listed row that is its ALT with listed neighbours (a delins that is two
                listed deletions together): n of the row's m ALT reads spell that row
                whole. Those carriers count at each row that holds them (RJ-28's indel
                twin), so one molecule can enter several rows' AD and mFSD size
                distributions. One flag per such row. Counts stand.
            NO_TELLING_BASE: under the sequence judge, at a pure insertion of 50 bp or
                more, no base within the haplotypes the judge reads tells REF's equal window
                from the ALT's once the guard's masks are read (the run reaches past the
                reads, or masks take every base that would tell), so every read is depth
                only: RD and AD 0 explained, not missing reads.
            TIED_WITH(chrom:pos:REF>ALT:n/m): under the sequence judge, n reads the
                judge holds back (depth only, or another allele) fit the row's ALT and
                this listed row alike, so they cannot tell the two apart: for every class
                within the judge's margin of ALT, the listed row is that class's own
                allele, or a neighbour on its best path without which that class falls
                behind ALT by the margin while ALT stays within it of the read's best.
                n counts reads in the row's depth; m is the row's AD. A read whose own
                alignment writes a deletion of 20 bases or more names a row only where
                that deletion is the named row or the row's own allele; an allele the
                input does not list is never named. One flag per listed row. Counts stand.
            UNEXPLAINED_READS(n/m): under the sequence judge, n of the row's m DP
                reads fit none of its candidate sequences (REF, ALT, the other alleles
                at its site, with every context) within ten confident mismatches. The
                fit rule makes such a read depth only where its aligner places it
                elsewhere at least as well (XS >= AS); otherwise its bases at the row
                decide it, so a row with many may count foreign reads (a paralog's, or
                reads placed at a homozygous deletion). Counts stand.
            UNIT_COUNT_UNSPANNED(change:bases/longest): at a deletion of 50 bp or
                more, another allele at its breakpoint (another unit count of a run
                beside it, `change` its length change, deleted bases negative) reads
                like the given deletion past what a read can spell: a read must hold
                `bases` bases from the junction windows' first base (the first difference
                and 24 more) to spell the count in full, and the longest is `longest`.
                A count nobody listed that no read can spell is held for nothing, so the
                given deletion's alt_count may include its carriers; a listed one is held
                (its reads are partial evidence). The flag changes no count.
        """
        flags: list[str] = []

        # ZERO_ALT: no confirmed ALT reads despite successful counting
        if counts.ad == 0:
            flags.append("ZERO_ALT")

        # PARTIAL_DOMINANT: more structural/partial evidence than confirmed ALT
        if counts.partial_alt > counts.ad:
            flags.append("PARTIAL_DOMINANT")

        # MNP_DISC_RATIO: for MNPs, always emit discriminating position ratio
        # as a diagnostic signal. Additionally, mark rescue eligibility
        # based on the configurable --rescue-mnp-threshold.
        ref_allele = variant.ref_allele
        alt_allele = variant.alt_allele
        if _is_mnp(ref_allele, alt_allele):
            disc = len(_mnp_discriminating_positions(variant))
            flags.append(f"MNP_DISC_RATIO({disc}/{len(ref_allele)})")
            if disc / len(ref_allele) <= self.config.rescue_mnp_threshold:
                flags.append(MNP_RESCUE_ELIGIBLE)

        # HIGH_N_FRACTION: high rate of N-bases at discriminating positions
        if counts.dp > 0 and counts.n_count / counts.dp > 0.05:
            frac = counts.n_count / counts.dp
            flags.append(f"HIGH_N_FRACTION({frac:.2f})")

        # NON_DISCRIMINATING_LOCUS: a sibling combination reconstructs the
        # reference haplotype, so REF and ALT are sequence-indistinguishable and
        # reads tie to NEITHER — surfaces an otherwise-silent zeroed RD/AD.
        if getattr(counts, "non_discriminating_locus", False):
            flags.append("NON_DISCRIMINATING_LOCUS")

        # SPLICE_SKIP_DOMINANT: at a deletion-type locus, more reads
        # asserted splicing over the deleted span (CIGAR N — excluded
        # from DP as no-observation) than confirmed ALT. RNA aligners
        # write large deletions as splices (STAR: any deletion ≥
        # alignIntronMin, default 21bp, becomes N), so a zeroed AD here
        # can mean the carriers exist but are represented as junctions —
        # inspect the locus in IGV before trusting AD=0.
        excluded = getattr(counts, "splice_skip_excluded", 0)
        if len(ref_allele) > len(alt_allele) and excluded > counts.ad:
            flags.append(f"SPLICE_SKIP_DOMINANT({excluded})")

        # CLIP_CANDIDATES: an insertion with no confirmed ALT, but reads whose
        # soft clips land where clip-represented tandem-duplication carriers
        # would (the engine's ±1bp Phase-3 clip window cannot claim them).
        # Needs >= 2 such reads so a single stray clip does not flag.
        clip_candidates = getattr(counts, "clip_candidates", 0)
        if len(alt_allele) > len(ref_allele) and counts.ad == 0 and clip_candidates >= 2:
            flags.append(f"CLIP_CANDIDATES({clip_candidates})")

        # SW_FALLBACK: reads scored by the Smith-Waterman fallback under the
        # PairHMM backend — the row's counts came partly from a different
        # scorer, and the variant's reference context was malformed upstream.
        sw_fallback = getattr(counts, "sw_fallback_reads", 0)
        if sw_fallback > 0:
            flags.append(f"SW_FALLBACK({sw_fallback})")

        # The reads carry a different allele than the input, more often than the
        # given one. The counts stay the given allele's; the flag names what the
        # reads show. No read carrying the given allele exactly (m = 0) points at
        # a mis-described input (OBSERVED_ALLELE); a present given allele beside a
        # more frequent one is a coexisting allele (COEXISTING_ALLELE).
        observed = getattr(counts, "observed_reads", 0)
        if observed > 0:
            given = counts.observed_given_reads
            name = "OBSERVED_ALLELE" if given == 0 else "COEXISTING_ALLELE"
            flags.append(
                f"{name}({variant.chrom}:{counts.observed_pos}:"
                f"{counts.observed_ref}>{counts.observed_alt}:{observed}/{given})"
            )

        # At a long deletion beside a run, another unit count present at its breakpoint holds
        # the ALT calls: a read counts ALT only where its bases tell the given count from it.
        # Named in the same form: n fragments whose ALT call it takes, m that tell the given count
        # (OBSERVED_ALLELE where none does). The counts stand as written.
        held = getattr(counts, "unit_count_allele", "")
        for entry in held.split("+") if held else ():
            allele, tally = entry.rsplit(":", 1)
            name = "OBSERVED_ALLELE" if tally.split("/")[1] == "0" else "COEXISTING_ALLELE"
            named = [
                f"{k}({variant.chrom}:{allele}:" for k in ("OBSERVED_ALLELE", "COEXISTING_ALLELE")
            ]
            if not any(f.startswith(p) for p in named for f in flags):
                flags.append(f"{name}({variant.chrom}:{entry})")

        # A listed allele at the row's site that the reads the judge holds back fit better than
        # ALT and REF, 3 or more of them and more than the row's ALT reads: named in the same
        # form (n reads, m the row's AD), unless that allele is already named. Counts stand.
        fits = getattr(counts, "fits_listed", "")
        for entry in fits.split("+") if fits else ():
            allele, tally = entry.rsplit(":", 1)
            name = "OBSERVED_ALLELE" if tally.split("/")[1] == "0" else "COEXISTING_ALLELE"
            named = [
                f"{k}({variant.chrom}:{allele}:" for k in ("OBSERVED_ALLELE", "COEXISTING_ALLELE")
            ]
            if not any(f.startswith(p) for p in named for f in flags):
                flags.append(f"{name}({variant.chrom}:{entry})")

        # A change at the ALT's shifted base the reads placed apart show on too few of
        # them (or in one pair orientation) for a haplotype's, left unmasked: a minority
        # haplotype carrying it would count ALT. The counts stand; the flag names it.
        minority = getattr(counts, "possible_minority", "")
        if minority:
            flags.append(f"POSSIBLE_MINORITY_HAPLOTYPE({variant.chrom}:{minority})")

        # An SNV listed beside an MNV holding its change counts the MNV's carriers as its
        # ALT (the sequence judge): name how many of its ALT reads spell each such MNV, so
        # the reads the two rows share are visible. The counts stand.
        shared = getattr(counts, "mnv_shared", "")
        for entry in shared.split("+") if shared else ():
            flags.append(f"MNV_SHARED({variant.chrom}:{entry})")

        # Its indel twin: a row listed beside another listed row that is its ALT with
        # listed neighbours (a delins that is two listed deletions together) counts that
        # row's carriers as its ALT; name how many of its ALT reads spell each such row,
        # so one molecule counting at several rows is visible. The counts stand.
        shared = getattr(counts, "indel_shared", "")
        for entry in shared.split("+") if shared else ():
            flags.append(f"INDEL_SHARED({variant.chrom}:{entry})")

        # Reads the sequence judge holds back that fit the ALT and a listed row alike: named per
        # listed row, so a row whose reads cannot tell its allele from a neighbour is visible
        # (RJ-34). The counts stand.
        tied = getattr(counts, "tied_with", "")
        for entry in tied.split("+") if tied else ():
            flags.append(f"TIED_WITH({variant.chrom}:{entry})")

        # Reads the sequence judge found no candidate sequence explains: depth only where
        # the aligner doubts them too (the fit rule), else judged by their bases at the
        # row. Named so a row counting foreign reads is visible. The counts stand.
        unexplained = getattr(counts, "unexplained_reads", 0)
        if unexplained > 0:
            flags.append(f"UNEXPLAINED_READS({unexplained}/{counts.dp})")

        # A long deletion's other unit count reading like it past what a read can spell: no
        # read can tell an unlisted one's carriers apart, so nothing is held for it (a listed
        # one is held); the flag names it and changes no count.
        unspanned = getattr(counts, "unit_count_unspanned", "")
        if unspanned:
            flags.append(f"UNIT_COUNT_UNSPANNED({unspanned})")

        # A long insertion's equal windows no base tells apart: every read depth only.
        if getattr(counts, "untold_windows", False):
            flags.append("NO_TELLING_BASE")

        return flags

    def _rescue_mnp_pass(
        self,
        prepared: list,
        full_counts: list,
        variants: list[Variant],
        bam_path: Path,
        sample_name: str,
    ) -> None:
        """Report the best-supported component of MNPs whose haplotype is dominated.

        Rescue is for MNPs whose carriers hold only a component of the annotated
        haplotype (e.g. SNVs on different molecules annotated as one MNP): the
        engine correctly reports the haplotype as absent and those carriers as
        ``partial_alt``, and rescue reports the best-supported component instead.

        Candidates are PASS MNPs flagged ``MNP_RESCUE_ELIGIBLE`` with
        ``partial_alt > ad``. The gate is dominance, not ``ad == 0``: a component
        carrier whose other discriminating base is masked counts as full ALT, and
        one such read must not block rescue.

        Each candidate's discriminating positions are re-counted as synthetic
        SNVs with the sample's own settings. When the best component beats the
        MNP's ``ad``, its BaseCounts replace the row's wholesale — every count,
        fragment, strand, strand-bias, mFSD and RNA column then comes from one
        counting pass, so the counting invariants hold on the written row — and
        the row's diagnostics are recomputed from them, plus
        ``RESCUED_COMPONENT(chrom:pos:REF>ALT)`` naming the adopted component,
        and a warning is logged. The MNP's own counts
        survive in ``gbcms_rescue`` (format: :func:`.rescue_audit.format_rescue_audit`;
        outcomes: :func:`_resolve_mnp_rescue`).

        Grouped MNPs are skipped (``outcome=skipped_grouped``): their reads are
        exclusively assigned against co-annotated siblings, and a sibling-free
        component re-count would hand contested reads back.

        MNPs whose haplotype the BAM shows are kept (``outcome=haplotype_confirmed``,
        no re-count): if even one read shows every changed base
        (``mnp_confirmed_alt > 0``), the annotated allele is present — e.g. a
        somatic change on top of a germline SNP — and adopting a component would
        report a different allele. Every correct rescue seen in real data had
        zero such reads; an error-made one needs a specific high-quality
        substitution at another changed base.

        ``gbcms_rescue`` is reset for every variant first: ``prepared`` is shared
        by all samples of a run, so a value set for an earlier sample would
        otherwise be written on this sample's rows.
        """
        for pv in prepared:
            pv.gbcms_rescue = ""

        rescue_start = time.perf_counter()
        # A row whose group holds another allele: that row may own its reads. A group
        # of one allele given twice holds none, so its rows are rescued as if alone.
        valid = [i for i, p in enumerate(prepared) if p.gbcms_status == "PASS"]
        contested = {
            i for i, sibs in zip(valid, sibling_lists(prepared, valid), strict=True) if sibs
        }
        outcomes: Counter[str] = Counter()
        candidates: list[tuple[int, list[tuple[int, str, str]]]] = []
        for i, (pv, counts) in enumerate(zip(prepared, full_counts, strict=True)):
            if (
                pv.gbcms_status != "PASS"
                or MNP_RESCUE_ELIGIBLE not in pv.gbcms_diagnostic.split(";")
                or counts.partial_alt <= counts.ad
            ):
                continue
            v = pv.variant
            contig = variants[i].output_chrom
            if i in contested:
                pv.gbcms_rescue = format_rescue_audit(OUTCOME_SKIPPED_GROUPED, counts)
                outcomes[OUTCOME_SKIPPED_GROUPED] += 1
                logger.debug(
                    "MNP rescue: %s:%d %s>%s skipped — co-annotated group %d owns its reads",
                    contig,
                    v.pos + 1,
                    v.ref_allele,
                    v.alt_allele,
                    pv.multi_allelic_group,
                )
                continue
            if counts.mnp_confirmed_alt > 0:
                pv.gbcms_rescue = format_rescue_audit(OUTCOME_HAPLOTYPE_CONFIRMED, counts)
                outcomes[OUTCOME_HAPLOTYPE_CONFIRMED] += 1
                logger.debug(
                    "MNP rescue: %s:%d %s>%s kept — %d read(s) show the whole haplotype",
                    contig,
                    v.pos + 1,
                    v.ref_allele,
                    v.alt_allele,
                    counts.mnp_confirmed_alt,
                )
                continue
            candidates.append((i, _mnp_discriminating_positions(v)))

        component_counts = (
            self._count_mnp_components(prepared, candidates, bam_path) if candidates else []
        )
        for (i, positions), components in zip(candidates, component_counts, strict=True):
            pv, original = prepared[i], full_counts[i]
            v = pv.variant
            contig = variants[i].output_chrom
            labels = [f"{contig}:{pos + 1}({ref}>{alt})" for pos, ref, alt in positions]
            entries = [
                f"{label}:{'ref_fail' if c is None else c.ad}"
                for label, c in zip(labels, components, strict=True)
            ]
            outcome, best = _resolve_mnp_rescue(
                original.ad, [None if c is None else c.ad for c in components]
            )
            outcomes[outcome] += 1
            if best is None:
                pv.gbcms_rescue = format_rescue_audit(outcome, original, entries)
                logger.log(
                    logging.WARNING if outcome == OUTCOME_REF_VALIDATION_FAILED else logging.DEBUG,
                    "MNP rescue: %s:%d %s>%s not rescued (%s) — MNP ad=%d partial_alt=%d, "
                    "components %s; counts left as the MNP evaluation",
                    contig,
                    v.pos + 1,
                    v.ref_allele,
                    v.alt_allele,
                    outcome,
                    original.ad,
                    original.partial_alt,
                    ",".join(entries),
                )
                continue
            adopted = components[best]
            assert adopted is not None, "_resolve_mnp_rescue adopts only counted components"
            full_counts[i] = adopted
            best_pos, best_ref, best_alt = positions[best]
            pv.gbcms_diagnostic = ";".join(
                [
                    *self._diagnostic_flags(v, adopted),
                    f"RESCUED_COMPONENT({contig}:{best_pos + 1}:{best_ref}>{best_alt})",
                ]
            )
            pv.gbcms_rescue = format_rescue_audit(outcome, original, entries, labels[best])
            logger.warning(
                "MNP rescue: %s:%d %s>%s now reports component %s (ALT %d, REF %d); the MNP "
                "itself had ALT %d (%d showing the whole haplotype), partial %d",
                contig,
                v.pos + 1,
                v.ref_allele,
                v.alt_allele,
                labels[best],
                adopted.ad,
                adopted.rd,
                original.ad,
                original.mnp_confirmed_alt,
                original.partial_alt,
            )

        if not outcomes:
            logger.debug("MNP rescue for %s: no candidates", sample_name)
            return
        logger.info(
            "MNP rescue for %s: %s (%.3fs)",
            sample_name,
            ", ".join(f"{name}={n}" for name, n in sorted(outcomes.items())),
            time.perf_counter() - rescue_start,
        )
        if outcomes[OUTCOME_RESCUED] and self.config.output.observations_parquet:
            logger.info(
                "Observations Parquet for %s records the MNP evaluation of %d rescued row(s); "
                "their written counts are the adopted component's (see gbcms_rescue)",
                sample_name,
                outcomes[OUTCOME_RESCUED],
            )
        if outcomes[OUTCOME_RESCUED] and self.config.output.mfsd_parquet:
            logger.info(
                "mFSD Parquet for %s: %d rescued row(s) keep the MNP's coordinates but carry "
                "the adopted component's fragment sizes (see gbcms_rescue in the MAF/VCF)",
                sample_name,
                outcomes[OUTCOME_RESCUED],
            )

    def _count_mnp_components(
        self,
        prepared: list,
        candidates: list[tuple[int, list[tuple[int, str, str]]]],
        bam_path: Path,
    ) -> list[list[Any | None]]:
        """Count every candidate's discriminating positions as synthetic SNVs.

        One batched prepare + count call. Returns, per candidate, one entry per
        position: the SNV's BaseCounts, or ``None`` where the synthetic SNV
        failed preparation. The MNP itself passed REF validation, so a failing
        component is an inconsistency — each one is logged as a warning.
        """
        rs = _get_rs()
        snvs = [
            rs.Variant(prepared[i].variant.chrom, pos, ref, alt, "SNP")
            for i, positions in candidates
            for pos, ref, alt in positions
        ]
        snv_prepared = rs.prepare_variants(
            snvs,
            str(self.config.reference_fasta),
            self.config.quality.context_padding,
            False,  # is_maf: synthetic 0-based coordinates, no MAF anchor handling
            self.config.threads,
            self.config.quality.adaptive_context,
            read_judge=self.config.alignment.read_judge,
        )
        # Each component is counted under its MNP row's exon-edge rule: the
        # boundary distance is measured over the MNP's REF span, so an adopted
        # component's counts and exon_boundary_dist are the row's.
        spans: list[tuple[int, int]] = []
        for i, positions in candidates:
            mnp = prepared[i].variant
            spans += [(mnp.pos, mnp.pos + len(mnp.ref_allele) - 1)] * len(positions)
        valid = []
        for sp, span in zip(snv_prepared, spans, strict=True):
            if sp.gbcms_status == "PASS":
                v = sp.variant  # a copy: set the span on it, then count it
                v.boundary_span = span
                valid.append(v)
        for sp in snv_prepared:
            if sp.gbcms_status != "PASS":
                logger.warning(
                    "MNP rescue: synthetic SNV %s:%d %s>%s failed preparation (%s) — "
                    "reported as ref_fail",
                    sp.variant.chrom,
                    sp.variant.pos + 1,
                    sp.variant.ref_allele,
                    sp.variant.alt_allele,
                    sp.gbcms_status_reason or sp.gbcms_status,
                )

        counted = iter(
            rs.count_bam_binned(
                str(bam_path),
                valid,
                [None] * len(valid),
                sibling_variants=[[] for _ in valid],
                **self._engine_kwargs(),
                # A second pass over the same BAM: its per-BAM warnings (records
                # without bases or qualities, an absent --umi-tag) were given by
                # the main pass.
                warn_per_bam=False,
            )
            if valid
            else []
        )
        flat = [next(counted) if sp.gbcms_status == "PASS" else None for sp in snv_prepared]

        per_candidate: list[list[Any | None]] = []
        offset = 0
        for _, positions in candidates:
            per_candidate.append(flat[offset : offset + len(positions)])
            offset += len(positions)
        return per_candidate

    def _load_variants(self) -> list[Variant]:
        """Load variants based on file extension.

        Delegates to the module-level :func:`read_variant_file`. The CLI pre-checks
        the extension at parse time (before Pydantic); an unsupported extension here
        means Pipeline was called programmatically — :func:`read_variant_file` raises
        ValueError as a defensive backstop.
        """
        return read_variant_file(self.config.variant_file)

    def _validate_bam_header(self, bam_path: Path, variants: list[Variant]) -> bool:
        """Check if BAM/CRAM header contains chromosomes from variants.

        Uses pysam auto-detect mode (no explicit format flag) so both BAM and
        CRAM files are handled transparently.  For CRAM files, ``reference_filename``
        is passed for correct header decoding.
        """
        try:
            import pysam

            # Auto-detect format (BAM/CRAM) — reference_filename is required for CRAM
            # decoding but harmless for BAM.
            with pysam.AlignmentFile(
                str(bam_path),
                reference_filename=str(self.config.reference_fasta),
            ) as bam:
                bam_chroms = set(bam.references)

            self._log_naming_difference(variants, sorted(bam_chroms), "BAM")
            norm_bam_chroms = {CoordinateKernel.contig_key(c) for c in bam_chroms}

            if variants:
                v = variants[0]
                norm_v_chrom = CoordinateKernel.contig_key(v.output_chrom)
                if norm_v_chrom not in norm_bam_chroms:
                    return False
            return True
        except Exception as e:
            logger.warning("Could not validate BAM/CRAM header: %s", e)
            return True

    def _load_contigs_from_fai(self) -> list[tuple[str, int]]:
        """Load contig names and lengths from the FASTA index (.fai).

        Returns a list of (name, length) tuples, used for VCF ##contig headers
        and to report contig-naming differences. Falls back to an empty list if
        the FAI is missing or malformed — neither use should fail the run.
        """
        fai_path = Path(str(self.config.reference_fasta) + ".fai")
        if not fai_path.exists():
            logger.warning(
                "FASTA index not found: %s — VCF ##contig headers will list only the "
                "variant file's contigs, without lengths",
                fai_path,
            )
            return []

        contigs: list[tuple[str, int]] = []
        try:
            with open(fai_path) as f:
                for line in f:
                    parts = line.strip().split("\t")
                    if len(parts) >= 2:
                        contigs.append((parts[0], int(parts[1])))
            logger.debug("Loaded %d contigs from %s", len(contigs), fai_path.name)
        except (ValueError, OSError) as e:
            logger.warning(
                "Failed to parse FASTA index %s: %s — VCF ##contig headers will list only "
                "the variant file's contigs, without lengths",
                fai_path,
                e,
            )
            return []
        return contigs

    def _output_file(self, sample_name: str, kind: str) -> Path:
        """``{output-dir}/{sample}{suffix}.{kind}``: the main output (``kind`` is
        ``maf``/``vcf``) and each companion file (``fsd.parquet``,
        ``mfsd_report.html``, ``observations.parquet``).

        Built from the sample name and suffix, never by swapping the main output's
        extension: ``Path.with_suffix`` drops dotted suffixes (``.genotyped``) and
        dotted sample names (``S.1``), which mispairs a companion with its output
        and lets two samples write the same file."""
        return self.config.output.directory / f"{sample_name}{self.config.output.suffix}.{kind}"

    def _write_output(
        self,
        sample_name: str,
        variants: list[Variant],
        counts_list: list,
        prepared: list | None = None,
    ) -> None:
        """Write results to output file.

        Args:
            sample_name: Name of the sample.
            variants: Original input variants.
            counts_list: Merged counts (one per variant, including zero-count stubs).
            prepared: PreparedVariant objects for normalization/validation info.
        """
        ext = "vcf" if self.config.output.format == OutputFormat.VCF else "maf"
        output_path = self._output_file(sample_name, ext)

        writer: VcfWriter | MafWriter
        if self.config.output.format == OutputFormat.VCF:

            # mode= is required so RNA-specific INFO/FORMAT headers and data fields
            # (SEN, ANT, ASEN, RED, SPL) are included when self.config.mode == "rna".
            # Without it, VcfWriter defaults to mode="dna" and RNA columns are silently absent.
            writer = VcfWriter(
                output_path,
                sample_name=sample_name,
                show_normalization=self.config.show_normalization,
                mfsd=self.config.output.mfsd,
                mode=self.config.mode,
                rescue_mnp=self.config.rescue_mnp,
                has_gtf=bool(getattr(self.config, "gtf", None)),
                command_line=self.config.command_line,
                reference_fasta=str(self.config.reference_fasta),
                contigs=self._declared_contigs,
            )
        else:
            # mode= is required so RNA-specific MAF columns (rna_sense_depth, etc.)
            # are appended when self.config.mode == "rna".
            # Without it, MafWriter defaults to mode="dna" and RNA columns are silently absent.
            writer = MafWriter(
                output_path,
                column_prefix=self.config.output.column_prefix,
                preserve_barcode=self.config.output.preserve_barcode,
                show_normalization=self.config.show_normalization,
                mfsd=self.config.output.mfsd,
                mode=self.config.mode,
                rescue_mnp=self.config.rescue_mnp,
                has_gtf=bool(getattr(self.config, "gtf", None)),
                command_line=self.config.command_line,
            )
        logger.debug(
            "Writer initialised: format=%s, mode=%s, sample=%s, path=%s",
            self.config.output.format.value,
            self.config.mode,
            sample_name,
            output_path,
        )

        with writer:
            for i, (v, counts) in enumerate(zip(variants, counts_list, strict=True)):
                pv = prepared[i] if prepared else None

                # Build norm_variant only when normalization display is enabled
                norm_v = None
                if pv and pv.was_normalized:
                    norm_v = Variant(
                        chrom=pv.variant.chrom,
                        pos=pv.variant.pos,
                        ref=pv.variant.ref_allele,
                        alt=pv.variant.alt_allele,
                        variant_type=VariantType(pv.variant.variant_type),
                    )

                writer.write(
                    v,
                    counts,
                    sample_name=sample_name,
                    gbcms_status=pv.gbcms_status if pv else "PASS",
                    gbcms_status_reason=pv.gbcms_status_reason if pv else "",
                    gbcms_diagnostic=pv.gbcms_diagnostic if pv else "",
                    gbcms_rescue=pv.gbcms_rescue if pv else "",
                    norm_variant=norm_v,
                )

        logger.debug("Results written to %s", output_path)

        # Write companion mFSD Parquet when --mfsd-parquet is enabled.
        # Delegates to the native Rust writer (no pyarrow dep). Rejected
        # variants carry Python zero-count stubs that PyO3 cannot cast as
        # BaseCounts, and they have no fragment sizes to write anyway — pass
        # only the counted (real BaseCounts) rows and say how many were left
        # out, so a row-count difference vs the MAF/VCF is explained.
        if self.config.output.mfsd_parquet:
            fsd_path = self._output_file(sample_name, "fsd.parquet")
            counted = [
                (v, c)
                for v, c in zip(variants, counts_list, strict=True)
                if not isinstance(c, types.SimpleNamespace)
            ]
            excluded = len(variants) - len(counted)
            with atomic_path(fsd_path) as fsd_tmp:
                _get_rs().write_fsd_parquet(
                    str(fsd_tmp),
                    [v.output_chrom for v, _ in counted],
                    [v.pos + 1 for v, _ in counted],  # 1-based MAF/VCF convention
                    [v.ref for v, _ in counted],
                    [v.alt for v, _ in counted],
                    [c for _, c in counted],
                )
            if excluded:
                logger.info(
                    "mFSD Parquet written: %s (%d variants; %d rejected "
                    "variant(s) excluded — no fragment data exists for them)",
                    fsd_path,
                    len(counted),
                    excluded,
                )
            else:
                logger.info(
                    "mFSD Parquet written: %s (%d variants)",
                    fsd_path,
                    len(counted),
                )

            # Generate mFSD HTML report when --mfsd-report is enabled.
            # Runs after parquet write since it reads the parquet file.
            if self.config.output.mfsd_report:
                try:
                    from .report import generate_mfsd_report

                    report_path = self._output_file(sample_name, "mfsd_report.html")
                    generate_mfsd_report(
                        parquet_path=fsd_path,
                        maf_path=output_path,
                        output_path=report_path,
                        min_alt=self.config.output.mfsd_report_min_alt,
                        max_variants=self.config.output.mfsd_report_max_variants,
                        sample_name=sample_name,
                    )
                except Exception:
                    logger.exception(
                        "mFSD report generation failed (non-fatal); " "main output is unaffected."
                    )
        elif self.config.output.mfsd:
            logger.debug(
                "mFSD analysis enabled but --mfsd-parquet not set; "
                "raw fragment size arrays not written to disk."
            )
