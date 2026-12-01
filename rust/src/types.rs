use pyo3::prelude::*;

// Python passes Variants back in (count_bam_binned, prepare_variants), so they keep
// the by-value FromPyObject that pyo3 0.28 made opt-in.
#[pyclass(from_py_object)]
#[derive(Debug, Clone)]
pub struct Variant {
    #[pyo3(get, set)]
    pub chrom: String,
    #[pyo3(get, set)]
    pub pos: i64, // 0-based
    #[pyo3(get, set)]
    pub ref_allele: String,
    #[pyo3(get, set)]
    pub alt_allele: String,
    #[pyo3(get, set)]
    pub variant_type: String, // "SNP", "INSERTION", "DELETION", "COMPLEX"
    /// Reference sequence around the variant (prep fetches it for indels and delins).
    /// Covers [ref_context_start, ref_context_start + len) in genomic coords.
    /// Read by the Phase-3 haplotypes, the pangenome matrix and the sibling guard;
    /// the exact-carrier rule and the windowed indel checks fall back to it without
    /// an `event_ref` (the windowed checks also where `event_ref` does not hold the
    /// bases).
    #[pyo3(get, set)]
    pub ref_context: Option<String>,
    /// Genomic start position (0-based) of the ref_context string.
    #[pyo3(get, set)]
    pub ref_context_start: i64,
    /// Span of the tandem repeat region surrounding the variant (0 if not in a repeat).
    /// Drives the PairHMM repeat-scaled gap blending, the windowed-scan width
    /// (`max(5, repeat_span + 2)`) and tract-cluster grouping reach. The
    /// Smith-Waterman penalties are constants and do not use it.
    #[pyo3(get, set)]
    pub repeat_span: usize,

    /// Transcript strand ('+' or '-') for RNA strandedness filtering.
    /// None in DNA mode — zero cost, no branching impact.
    #[pyo3(get, set)]
    pub gene_strand: Option<char>,

    /// For a pure indel: the 0-based half-open reference interval it slides
    /// over without changing the haplotype (its shift-equivalence region; see
    /// `counting::window`). Prep measures it over its own reference fetch,
    /// sized to the event, so a long duplication or tract is not cut at the
    /// edge of `ref_context`. None otherwise; counting then slides over
    /// `ref_context`.
    #[pyo3(get)]
    pub shift_region: Option<(i64, i64)>,

    /// Reference bases around the event, with their 0-based start: its change
    /// interval plus a margin each side (60 bases, or the insertion's length
    /// plus 3 when longer), widened where the exact-carrier rule's windows need
    /// more, up to 16,384 bases. Prep fetches them for every variant that
    /// passes validation, SNVs and MNPs included (those carry no
    /// `ref_context`), and for the decomposed twin. The exact-carrier rule, the
    /// ALT-side read judgments, the observed-allele diagnostic and the windowed
    /// indel checks' placement equivalence read them.
    #[pyo3(get)]
    pub event_ref: Option<(i64, String)>,

    /// The 0-based inclusive reference span the exon-boundary distance (the
    /// `exon_boundary_dist` column, and so the RNA BAQ rule) is measured over.
    /// None: the variant's own REF span. MNP rescue sets it on each component it
    /// re-counts to the MNP's span, so the component is counted under the MNP
    /// row's rule and reports the row's distance.
    #[pyo3(get, set)]
    pub boundary_span: Option<(i64, i64)>,

    /// The input's other substitution rows inside the reference prep holds for a
    /// deletion of 50 bp or more (`event_ref`): 0-based POS, REF, ALT. A change its
    /// carriers share that one of them lists is that row's allele, a neighbour, never
    /// another breakpoint's (#285). Empty for any other variant, and for one prep did
    /// not make.
    #[pyo3(get)]
    pub listed_neighbours: Vec<(i64, String, String)>,

    /// The input's other rows (PASS) whose REF span lies within a read's reach of this
    /// row's (`judge::READ_REACH` each side): 0-based POS, REF, ALT, upper case, in
    /// position order. The haplotype judge builds this row's haplotypes from them; prep
    /// fills it from the whole input, so no bin geometry can change it. The decomposed
    /// twin carries its parent's.
    #[pyo3(get)]
    pub reach_rows: Vec<(i64, String, String)>,

    /// Prep was told the rules, so it left `reach_rows` unrecorded (the rules read them only
    /// at a row routed to the judge, `judge_routed`). The sequence judge refuses such a row: judged without the rows in its reach,
    /// its reads would be weighed against too few candidate sequences, silently. False for
    /// a row built by hand, never prepared, which lists no other row.
    pub reach_unrecorded: bool,

    /// Prep routed this row to the sequence judge although the call is told the rules
    /// (RJ-25, 2026-11-03): an SNV row (one base differing, after trimming: REF and ALT one base
    /// each, or a same-length row kept with its padding), where the input lists an indel or
    /// delins whose REF span meets the row's site (the judge's `meets`, after its `beside`
    /// step). The rules' single-base check weighs no listed allele that changes the
    /// length, so a read that spells one counts ALT; the judge holds that allele as a site
    /// state and calls the read partial evidence, as a deletion of 50 bp or more already goes
    /// to a by-bases junction judge. Whole-input, so no bin geometry can change it; the row
    /// records its rows in reach. Prep's; not exposed to Python.
    pub judge_routed: bool,

    /// Reference bases a whole read reaches each side of an event the exact-carrier rule
    /// judges, with their 0-based start (covering `event_ref`): a read the aligner placed
    /// a unit off in a repeat is read whole over all its bases. For a deletion of 50 bp or
    /// more, as many bases again past it as it deletes: its other alleles at its breakpoint
    /// are read past where they first differ from it (#297). Prep's; None otherwise.
    pub whole_ref: Option<(i64, String)>,

    /// The input's other insertion, deletion and delins rows (PASS) inside the reference
    /// prep holds for a deletion of 50 bp or more (`whole_ref`, else `event_ref`): 0-based
    /// POS, REF, ALT, upper case. Another allele at the deletion's breakpoint whose bases are
    /// the ALT's with one of them applied is the deletion with that listed neighbour, never
    /// another allele (#297; `listed_neighbours` holds the substitution rows). Empty for any
    /// other variant. Prep's; not exposed to Python.
    pub listed_indels: Vec<(i64, String, String)>,
}

#[pymethods]
impl Variant {
    #[new]
    #[pyo3(signature = (chrom, pos, ref_allele, alt_allele, variant_type, ref_context=None, ref_context_start=0, repeat_span=0, gene_strand=None, shift_region=None, event_ref=None, boundary_span=None))]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        chrom: String,
        pos: i64,
        ref_allele: String,
        alt_allele: String,
        variant_type: String,
        ref_context: Option<String>,
        ref_context_start: i64,
        repeat_span: usize,
        gene_strand: Option<char>,
        shift_region: Option<(i64, i64)>,
        event_ref: Option<(i64, String)>,
        boundary_span: Option<(i64, i64)>,
    ) -> Self {
        Variant {
            chrom,
            pos,
            ref_allele,
            alt_allele,
            variant_type,
            ref_context,
            ref_context_start,
            repeat_span,
            gene_strand,
            shift_region,
            event_ref,
            boundary_span,
            listed_neighbours: Vec::new(),
            reach_rows: Vec::new(),
            reach_unrecorded: false,
            judge_routed: false,
            whole_ref: None,
            listed_indels: Vec::new(),
        }
    }
}

/// Per-variant counts of the rule that decided each depth read (DP reads only;
/// u64 so a pass's sum cannot overflow),
/// for the Phase stats line and the counting pass's totals. They change no count
/// and reach no output column.
#[derive(Debug, Clone, Copy, Default)]
pub struct DecisionTally {
    /// REF calls withdrawn: the read spans neither informative window.
    pub ref_withdrawn: u64,
    /// ALT calls withdrawn: neither ALT-side window, bases fit both alleles or
    /// could not be judged.
    pub alt_withdrawn: u64,
    /// Of those, the reads whose bases could not be judged (warned per variant).
    pub alt_unjudged: u64,
    /// ALT calls kept by the read's own bases.
    pub alt_by_bases: u64,
    /// Reads the exact-carrier rule judged.
    pub carrier_judged: u64,
    /// Reads it could not judge, left to the previous classifier (warned).
    pub carrier_fallback: u64,
    /// Reads the junction judge decided or left as depth (deletions of 50+ bp).
    pub junction_judged: u64,
    /// REF reads excluded as a sibling's ALT (the multi-allelic REF guard), REF reads
    /// withdrawn for another allele of REF's length included.
    pub sibling_ref_excluded: u64,
    /// ALT reads claimed by a sibling (the AD-claiming guard).
    pub sibling_alt_claimed: u64,
    /// Reads admitted by the soft-clipped bases that carry their allele.
    pub clip_admitted: u64,
    /// An MNV's reads its bases leave untold, given their mate's call (RJ-36's mate rule).
    pub mate_told: u64,
}

impl DecisionTally {
    /// Field-wise sum, for the pass's totals.
    pub fn add(&mut self, o: &DecisionTally) {
        self.ref_withdrawn += o.ref_withdrawn;
        self.alt_withdrawn += o.alt_withdrawn;
        self.alt_unjudged += o.alt_unjudged;
        self.alt_by_bases += o.alt_by_bases;
        self.carrier_judged += o.carrier_judged;
        self.carrier_fallback += o.carrier_fallback;
        self.junction_judged += o.junction_judged;
        self.sibling_ref_excluded += o.sibling_ref_excluded;
        self.sibling_alt_claimed += o.sibling_alt_claimed;
        self.clip_admitted += o.clip_admitted;
        self.mate_told += o.mate_told;
    }
}

// Python passes BaseCounts back in (write_fsd_parquet).
#[pyclass(from_py_object)]
#[derive(Debug, Clone, Default)]
pub struct BaseCounts {
    // Basic counts
    #[pyo3(get)]
    pub dp: u32,
    #[pyo3(get)]
    pub rd: u32,
    #[pyo3(get)]
    pub ad: u32,

    // Strand-specific counts
    #[pyo3(get)]
    pub dp_fwd: u32,
    #[pyo3(get)]
    pub rd_fwd: u32,
    #[pyo3(get)]
    pub ad_fwd: u32,
    #[pyo3(get)]
    pub dp_rev: u32,
    #[pyo3(get)]
    pub rd_rev: u32,
    #[pyo3(get)]
    pub ad_rev: u32,

    // Fragment counts: per-fragment allele resolved by quality-weighted
    // consensus with an INDEL structural-priority override and a discard band
    // for within-threshold ties (see shared::fragment::FragmentEvidence::resolve).
    #[pyo3(get)]
    pub dpf: u32,
    #[pyo3(get)]
    pub rdf: u32,
    #[pyo3(get)]
    pub adf: u32,

    // Fragment strand counts
    #[pyo3(get)]
    pub rdf_fwd: u32,
    #[pyo3(get)]
    pub rdf_rev: u32,
    #[pyo3(get)]
    pub adf_fwd: u32,
    #[pyo3(get)]
    pub adf_rev: u32,

    // Stats
    #[pyo3(get)]
    pub sb_pval: f64,
    #[pyo3(get)]
    pub sb_or: f64,
    #[pyo3(get)]
    pub fsb_pval: f64,
    #[pyo3(get)]
    pub fsb_or: f64,

    // Homopolymer decomposition
    /// True if the decomposed (corrected) allele was used because it
    /// produced a higher alt_count than the original allele.
    #[pyo3(get)]
    pub used_decomposed: bool,

    // ── mFSD: Fragment Size Distribution counts ───────────────────────────────
    // Number of fragments in each Krewlyzer size class (valid cfDNA range only;
    // 50–1000 bp with a non-zero TLEN). Gate downstream stats on mfsd_ks_valid.
    /// Fragments classified as REF and with a valid insert size.
    #[pyo3(get)]
    pub mfsd_ref_count: u32,
    /// Fragments classified as ALT and with a valid insert size.
    #[pyo3(get)]
    pub mfsd_alt_count: u32,
    /// Fragments that are neither REF nor ALT, nor an N base (third allele).
    #[pyo3(get)]
    pub mfsd_nonref_count: u32,
    /// Fragments where the base at the variant position was called 'N'.
    #[pyo3(get)]
    pub mfsd_n_count: u32,

    // ── mFSD: Mean fragment sizes ─────────────────────────────────────────────
    /// Mean fragment size (bp) for REF-classified fragments. NaN when the class is empty (0.0, unset, when mFSD is off).
    #[pyo3(get)]
    pub mfsd_ref_mean: f64,
    /// Mean fragment size (bp) for ALT-classified fragments. NaN when the class is empty (0.0, unset, when mFSD is off).
    #[pyo3(get)]
    pub mfsd_alt_mean: f64,
    /// Mean fragment size (bp) for NonREF-classified fragments. NaN when the class is empty (0.0, unset, when mFSD is off).
    #[pyo3(get)]
    pub mfsd_nonref_mean: f64,
    /// Mean fragment size (bp) for N-classified fragments. NaN when the class is empty (0.0, unset, when mFSD is off).
    #[pyo3(get)]
    pub mfsd_n_mean: f64,

    // ── mFSD: Log-Likelihood Ratios ───────────────────────────────────────────
    // LLR = mean over the class's fragments of log(P_tumor(size) / P_healthy(size)).
    // Positive = tumor-like (short fragments); negative = healthy-like (long). NaN
    // for an empty class.
    /// Mean per-fragment LLR for ALT-classified fragments (n = `mfsd_alt_count`).
    #[pyo3(get)]
    pub mfsd_alt_llr: f64,
    /// Mean per-fragment LLR for REF-classified fragments (n = `mfsd_ref_count`).
    #[pyo3(get)]
    pub mfsd_ref_llr: f64,

    // ── mFSD: Pairwise KS comparisons (6 pairs × 3 values = 18 fields) ───────
    // Each triad: (delta = mean_A - mean_B, KS D-statistic, KS p-value).
    // The D-statistic is NaN when either class has fewer than mfsd::MIN_FOR_KS (5)
    // fragments; the p-value is then 1.0, a placeholder (delta is still the mean
    // difference when both classes have fragments). Check mfsd_ks_valid
    // (Python-derived, D not NaN) before interpreting these values.

    /// ALT vs REF: mean(ALT) − mean(REF)
    #[pyo3(get)]
    pub mfsd_delta_alt_ref: f64,
    /// ALT vs REF: KS D-statistic
    #[pyo3(get)]
    pub mfsd_ks_alt_ref: f64,
    /// ALT vs REF: KS p-value
    #[pyo3(get)]
    pub mfsd_pval_alt_ref: f64,
    /// ALT vs REF: Benjamini-Hochberg FDR q-value for `mfsd_pval_alt_ref`,
    /// corrected across all variants with a valid alt-vs-REF KS test in the
    /// sample. The report's LEANS-SOMATIC class uses this q-value, not the raw
    /// p-value. When the KS test did not run (too few fragments) it stays the
    /// p-value placeholder, 1.0, outside the BH family; it equals the p-value until
    /// the post-counting BH pass runs.
    #[pyo3(get)]
    pub mfsd_qval_alt_ref: f64,

    /// ALT vs NonREF: mean(ALT) − mean(NonREF)
    #[pyo3(get)]
    pub mfsd_delta_alt_nonref: f64,
    /// ALT vs NonREF: KS D-statistic
    #[pyo3(get)]
    pub mfsd_ks_alt_nonref: f64,
    /// ALT vs NonREF: KS p-value
    #[pyo3(get)]
    pub mfsd_pval_alt_nonref: f64,

    /// REF vs NonREF: mean(REF) − mean(NonREF)
    #[pyo3(get)]
    pub mfsd_delta_ref_nonref: f64,
    /// REF vs NonREF: KS D-statistic
    #[pyo3(get)]
    pub mfsd_ks_ref_nonref: f64,
    /// REF vs NonREF: KS p-value
    #[pyo3(get)]
    pub mfsd_pval_ref_nonref: f64,

    /// ALT vs N: mean(ALT) − mean(N)
    #[pyo3(get)]
    pub mfsd_delta_alt_n: f64,
    /// ALT vs N: KS D-statistic
    #[pyo3(get)]
    pub mfsd_ks_alt_n: f64,
    /// ALT vs N: KS p-value
    #[pyo3(get)]
    pub mfsd_pval_alt_n: f64,

    /// REF vs N: mean(REF) − mean(N)
    #[pyo3(get)]
    pub mfsd_delta_ref_n: f64,
    /// REF vs N: KS D-statistic
    #[pyo3(get)]
    pub mfsd_ks_ref_n: f64,
    /// REF vs N: KS p-value
    #[pyo3(get)]
    pub mfsd_pval_ref_n: f64,

    /// NonREF vs N: mean(NonREF) − mean(N)
    #[pyo3(get)]
    pub mfsd_delta_nonref_n: f64,
    /// NonREF vs N: KS D-statistic
    #[pyo3(get)]
    pub mfsd_ks_nonref_n: f64,
    /// NonREF vs N: KS p-value
    #[pyo3(get)]
    pub mfsd_pval_nonref_n: f64,

    // ── mFSD: Nucleosomal fraction fields ────────────────────────────────────
    // Sub-nucleosomal (<150bp) and mono-nucleosomal (150–200bp) fractions for
    // REF and ALT fragment populations. These enable CH-vs-ctDNA differentiation:
    // ctDNA tends to show sub-nucleosomal enrichment; CH mirrors REF distribution.
    // NaN when the denominator (class count) is zero.

    /// Fraction of REF fragments < 150bp (sub-nucleosomal).
    #[pyo3(get)]
    pub mfsd_sub_nuc_ref_frac: f64,
    /// Fraction of ALT fragments < 150bp (sub-nucleosomal).
    #[pyo3(get)]
    pub mfsd_sub_nuc_alt_frac: f64,
    /// Sub-nucleosomal enrichment ratio: ALT frac / REF frac.
    /// Values > 1.0 suggest ALT fragments are enriched in short sizes (ctDNA-like).
    /// Values ≈ 1.0: ALT mirrors the REF distribution (no size evidence; not
    /// evidence for clonal hematopoiesis).
    #[pyo3(get)]
    pub mfsd_sub_nuc_enrichment: f64,
    /// Fraction of REF fragments in 150–200bp range (mono-nucleosomal).
    #[pyo3(get)]
    pub mfsd_mono_nuc_ref_frac: f64,
    /// Fraction of ALT fragments in 150–200bp range (mono-nucleosomal).
    #[pyo3(get)]
    pub mfsd_mono_nuc_alt_frac: f64,

    // ── mFSD: Raw size arrays (for --mfsd-parquet export) ────────────────────
    // Populated only with --mfsd (empty otherwise), and copied to disk only when
    // --mfsd-parquet is set.
    // NOT exported via PyO3 — written directly to Parquet by write_fsd_parquet()
    // in parquet_writer.rs, avoiding an FFI round-trip and the pyarrow dependency.
    /// Raw REF fragment sizes (bp). Internal only; use write_fsd_parquet() to persist.
    pub ref_sizes: Vec<u32>,
    /// Raw ALT fragment sizes (bp). Internal only; use write_fsd_parquet() to persist.
    pub alt_sizes: Vec<u32>,

    // ── Universal additions (both DNA and RNA modes) ───────────────────────
    /// Reads with MAPQ == 0 at this locus.
    #[pyo3(get)]
    pub mq0_count: u32,
    /// Median distance of ALT-supporting bases to read end.
    #[pyo3(get)]
    pub alt_dist_end_median: f64,
    /// Median distance of REF-supporting bases to read end.
    #[pyo3(get)]
    pub ref_dist_end_median: f64,

    // ── Decomposed ALT counting (diagnostic, all variant types) ──────────
    // Enables DMP-compatible "any evidence of ALT" counting alongside the
    // strict block-match AD. Invariant: any_alt = ad + partial_alt.
    //
    // For SNPs/indels: any_alt == ad, partial_alt == 0 (no partial concept).
    // For MNPs: any_alt >= ad when reads match ALT at some but not all
    //           discriminating positions.
    // For complex: any_alt >= ad from masked comparison partial matches.

    /// Reads with ANY evidence of ALT at ≥1 discriminating position.
    /// Relaxed counting: includes both full ALT matches (ad) and partial
    /// matches where some positions match ALT. DMP-compatible metric.
    #[pyo3(get)]
    pub any_alt: u32,

    /// Reads with PARTIAL ALT match only (some but not all discriminating
    /// positions match ALT). any_alt = ad + partial_alt.
    #[pyo3(get)]
    pub partial_alt: u32,

    /// MNP ALT reads whose every discriminating base was read (none masked
    /// for base quality, none N): reads that show the whole haplotype rather
    /// than inferring it from an unmasked subset. A subset of `ad`; always 0
    /// for non-MNP variants. Not an output column — the MNP rescue pass uses
    /// it to tell a present haplotype from one only its components carry.
    #[pyo3(get)]
    pub mnp_confirmed_alt: u32,

    /// Reads with N base at ≥1 discriminating position (NAD in VCF).
    /// N bases arise from duplex collapsing (fgbio masks disagreeing bases)
    /// or sequencer failure. These reads are uninformative (neither REF nor
    /// ALT) but tracking them separately from true third-allele reads enables
    /// downstream QC: n_count/DP ratio flags duplex masking hotspots.
    /// Follows bam-readcount's explicit N:count separation model.
    ///
    /// Depth decomposition: DP = RD + AD + partial_alt + n_count + other
    /// where "other" = third-allele + low-BQ reads (implicit).
    #[pyo3(get)]
    pub n_count: u32,

    // ── RNA-specific (zeroed in DNA mode via Default) ─────────────────────
    /// Total reads on the transcript sense strand (SEN in VCF).
    #[pyo3(get)]
    pub sense_depth: u32,
    /// Total reads on the antisense strand (ANT in VCF).
    #[pyo3(get)]
    pub antisense_depth: u32,
    /// ALT reads on the transcript sense strand (ASEN in VCF).
    #[pyo3(get)]
    pub sense_strand_alt_count: u32,
    /// ALT reads on the antisense strand.
    #[pyo3(get)]
    pub antisense_strand_alt_count: u32,
    /// True if locus overlaps a known A-to-I RNA editing site (RED in VCF).
    #[pyo3(get)]
    pub rna_editing_site_overlap: bool,
    /// Reads supporting ALT that span a splice junction — CIGAR N (SPL in VCF).
    #[pyo3(get)]
    pub splice_spanning_count: u32,
    /// Reads excluded by the splice-skip triage: their CIGAR N spans every
    /// discriminating position, so they observe nothing at this locus and
    /// count toward neither DP nor DPF. Diagnostic only (feeds the
    /// SPLICE_SKIP_DOMINANT flag); not an output column. At deletion loci a
    /// large value with ad == 0 can mean the aligner represented a genuine
    /// large deletion as a splice (STAR writes deletions ≥ alignIntronMin,
    /// default 21bp, as N).
    #[pyo3(get)]
    pub splice_skip_excluded: u32,
    /// Depth-contributing reads (first-class, anchor-overlapping — the DP
    /// population) that the PairHMM backend's pangenomic haplotype matrix
    /// could not evaluate: its reference context is missing (prep's fetch
    /// failed, e.g. an indel near a contig end — length-changing variants
    /// only; MNPs have none by design), does not contain the variant, or the
    /// ALT haplotype exceeds `MAX_HAP_LEN` (very long insertions). Such reads
    /// are scored by the Smith-Waterman fallback where SW can run, and
    /// otherwise left NEITHER. Zero on the traced real runs. Diagnostic only (feeds the
    /// SW_FALLBACK flag and a per-variant WARN); not an output column. Always 0
    /// under the explicit SW backend, where SW is the chosen scorer.
    #[pyo3(get)]
    pub sw_fallback_reads: u32,
    /// Insertion loci only: first-class reads carrying a soft clip ≥ 8bp
    /// whose clip boundary lies within the insert's duplication reach
    /// (anchor ± (insert length + 10)) — where clip-represented carriers of
    /// a tandem duplication land. Diagnostic only (feeds CLIP_CANDIDATES when
    /// no ALT is confirmed); not an output column; 0 for other variant types.
    #[pyo3(get)]
    pub clip_candidates: u32,
    /// The allele the reads carry when it is not the given one
    /// (`counting::observed`): 1-based VCF-style POS, REF and ALT, and how many
    /// reads carry it exactly (0 when none is named). Diagnostic only (feeds
    /// OBSERVED_ALLELE); no count changes.
    #[pyo3(get)]
    pub observed_pos: i64,
    #[pyo3(get)]
    pub observed_ref: String,
    #[pyo3(get)]
    pub observed_alt: String,
    #[pyo3(get)]
    pub observed_reads: u32,
    /// Reads that carry the given ALT exactly over the same stretch (the m in
    /// OBSERVED_ALLELE's n/m).
    #[pyo3(get)]
    pub observed_given_reads: u32,
    /// A change at the ALT's shifted base too few of the reads placed apart from the
    /// event carry to be a haplotype's (or carried in one pair orientation), left
    /// unmasked, as `POS:REF>ALT:c/n` (1-based POS; c carriers of n reads placed apart);
    /// empty when none. Diagnostic only (feeds POSSIBLE_MINORITY_HAPLOTYPE); no count
    /// changes.
    #[pyo3(get)]
    pub possible_minority: String,
    /// Under the haplotype judge, at a substitution: per co-listed row holding its change
    /// (an MNV beside its component SNV, whose carriers count as this row's ALT), how many
    /// of the ALT reads spell that row whole, as `POS:REF>ALT:n/m` (1-based POS; n of the
    /// m ALT reads), several joined by `+`; empty when none. Diagnostic only (feeds
    /// MNV_SHARED); no count changes.
    #[pyo3(get)]
    pub mnv_shared: String,
    /// Under the haplotype judge: per listed row that is this row's ALT with listed
    /// neighbours (a delins that is two listed deletions together, RJ-28's indel twin,
    /// whose carriers count as this row's ALT), how many of the ALT reads spell that row
    /// whole, as `POS:REF>ALT:n/m` (1-based POS; n of the m ALT reads), several joined by
    /// `+`; empty when none. Diagnostic only (feeds INDEL_SHARED); no count changes.
    #[pyo3(get)]
    pub indel_shared: String,
    /// Under the haplotype judge: reads counted in DP whose bases fit none of the row's
    /// candidate sequences (REF, ALT, the other alleles at its site, with every context)
    /// within ten confident mismatches. The fit rule makes such a read depth only where
    /// its aligner places it elsewhere at least as well (XS >= AS); otherwise its margin
    /// decides it. 0 under the rules. Diagnostic only (feeds UNEXPLAINED_READS); no count
    /// changes.
    #[pyo3(get)]
    pub unexplained_reads: u32,
    /// Under the haplotype judge: per listed row (another input row within reach) that reads
    /// the judge holds back tie ALT with (RJ-34: each class within DELTA of ALT holds it, as its
    /// own allele or as a neighbour on its best path without which it falls DELTA behind ALT
    /// while ALT stays within DELTA of the read's best), as `POS:REF>ALT:n/m` (1-based POS; n
    /// such reads in the row's depth, m the row's AD), several joined by `+`; empty when none.
    /// A read whose own alignment writes a deletion of 20 bases or more names a row only where
    /// that deletion is the named row or the row's own allele.
    /// Diagnostic only (feeds TIED_WITH); no count changes.
    #[pyo3(get)]
    pub tied_with: String,
    /// Under the haplotype judge: per listed allele at the row's site that reads the judge
    /// holds back fit better than ALT and REF (by DELTA or more), where 3 or more do and they
    /// outnumber the row's ALT reads, as `POS:REF>ALT:n/m` (1-based POS; n such reads, m the
    /// row's AD), several joined by `+`; empty when none. Diagnostic only (feeds
    /// OBSERVED_ALLELE where m is 0, else COEXISTING_ALLELE); no count changes.
    #[pyo3(get)]
    pub fits_listed: String,
    /// At a deletion of 50 bp or more: another allele at its breakpoint (another unit count
    /// of a run beside it, #297) that reads like the ALT past what a read can spell, as
    /// `CHANGE:BASES/LONGEST` (its length change, deleted bases negative; the bases a read
    /// must hold from the junction windows' first base to spell it in full: the first
    /// difference and 24 more; the longest read); empty when none. No read can tell an
    /// unlisted one's carriers from the ALT's, so the rule holds nothing for it (a listed one
    /// is held wherever it first differs). Diagnostic only (feeds UNIT_COUNT_UNSPANNED); no
    /// count changes.
    #[pyo3(get)]
    pub unit_count_unspanned: String,
    /// At a deletion of 50 bp or more: each other unit count present at its breakpoint that
    /// takes ALT calls (listed, or found from the reads; an ALT read counts only where its
    /// bases tell the given count from it), as `POS:REF>ALT:n/m` (1-based POS of the given
    /// deletion's anchor; n fragments fitting the ALT's windows whose ALT call it takes, m
    /// that tell the given count from it), several joined by `+`; empty when none. Diagnostic only (feeds
    /// OBSERVED_ALLELE where m is 0, else COEXISTING_ALLELE); no count changes.
    #[pyo3(get)]
    pub unit_count_allele: String,
    /// Under the sequence judge, at a pure insertion of 50 bp or more: no base within the
    /// haplotypes the judge reads tells REF's equal window from the ALT's once the guard's
    /// masks are read (a run past the reads' reach, or masks over every telling base), so
    /// every read is depth only. Diagnostic only (feeds NO_TELLING_BASE); no count changes.
    #[pyo3(get)]
    pub untold_windows: bool,
    /// Reads processed with the requested `--umi-tag` present. Internal only
    /// (no Python getter): summed per BAM to warn when a requested UMI tag is
    /// never seen and fragment grouping silently fell back to QNAME.
    pub umi_tagged_reads: u32,
    /// Which rule decided each depth read. Internal only (no Python getter):
    /// logged per variant and summed per counting pass.
    pub decisions: DecisionTally,

    // ── GTF-informed annotation (None when no GTF provided) ──────────────
    /// Distance (bp) from the variant's REF span to the nearest annotated exon
    /// boundary (EBD in VCF); 0 when a boundary lies inside the span. None when
    /// no GTF is provided. Used for BAQ suppression at splice sites. Only
    /// populated in RNA mode with `--gtf`.
    #[pyo3(get)]
    pub exon_boundary_dist: Option<i32>,

    // ── Per-transcript counts (empty when no GTF or no overlap) ─────
    /// Per-transcript read-level counts (TXRC in VCF).
    /// Format: "ENST...:AD,RD,DP|ENST...:AD,RD,DP"
    /// Empty string when no GTF, no overlapping transcripts, or DNA mode.
    #[pyo3(get)]
    pub transcript_read_counts: String,

    /// Per-transcript fragment-level counts (TXFC in VCF).
    /// Format: "ENST...:ADF,RDF,DPF|ENST...:ADF,RDF,DPF"
    /// Empty string when no GTF, no overlapping transcripts, or DNA mode.
    #[pyo3(get)]
    pub transcript_fragment_counts: String,

    // ── Allele-Specific Junction Divergence (ASJD) ──────────────────
    // All fields default to false/0.0/"" via #[derive(Default)], producing
    // clean output when no GTF is provided or in DNA mode.

    /// True when Fisher's exact test p < 0.05 for junction divergence.
    #[pyo3(get)]
    pub asjd_flag: bool,
    /// Raw Fisher exact p-value (1.0 when no divergence or insufficient data).
    #[pyo3(get)]
    pub asjd_pval: f64,
    /// Benjamini-Hochberg FDR-corrected q-value (set post-counting).
    #[pyo3(get)]
    pub asjd_qval: f64,

    /// Dominant REF junction as "start-end" (empty when no junction reads).
    #[pyo3(get)]
    pub asjd_ref_junction: String,
    /// Dominant ALT junction as "start-end".
    #[pyo3(get)]
    pub asjd_alt_junction: String,

    /// Splice motif for REF junction (GT-AG, GC-AG, AT-AC, or OTHER).
    #[pyo3(get)]
    pub asjd_ref_motif: String,
    /// Splice motif for ALT junction.
    #[pyo3(get)]
    pub asjd_alt_motif: String,

    /// Whether the REF dominant junction matches a GTF-annotated intron.
    #[pyo3(get)]
    pub asjd_ref_known: bool,
    /// Whether the ALT dominant junction matches a GTF-annotated intron.
    #[pyo3(get)]
    pub asjd_alt_known: bool,

    /// REF reads supporting the dominant junction.
    #[pyo3(get)]
    pub asjd_n_ref_junc: u32,
    /// ALT reads supporting the dominant junction.
    #[pyo3(get)]
    pub asjd_n_alt_junc: u32,
    /// Total REF reads with any splice junction.
    #[pyo3(get)]
    pub asjd_n_ref_total: u32,
    /// Total ALT reads with any splice junction.
    #[pyo3(get)]
    pub asjd_n_alt_total: u32,

    /// Semicolon-separated diagnostic flags (e.g., "LOW_ALT_JUNC;NOVEL_ALT_JUNC").
    #[pyo3(get)]
    pub asjd_diagnostic: String,

    /// True when the pangenomic haplotype matrix has a REF-class haplotype byte-
    /// identical to an ALT-class one (a sibling combination reconstructs the
    /// reference). REF and ALT are then sequence-indistinguishable, so reads tie to
    /// NEITHER — surfaced as the `NON_DISCRIMINATING_LOCUS` diagnostic so the zeroed
    /// RD/AD is explained rather than silent. PairHMM backend only.
    #[pyo3(get)]
    pub non_discriminating_locus: bool,
}

/// Allele state of one molecule at one variant, as resolved by
/// [`FragmentEvidence::resolve`](crate::shared::fragment::FragmentEvidence::resolve).
///
/// REF is first-class (not "absence of ALT") because reference-allele observations are
/// themselves signal for some consumers. `NEITHER` is split into `N` (an ambiguous base —
/// in consensus BAMs this marks a *strand-discordant* molecule) and `OTHER` (a third
/// allele / no-consensus), because the two mean different things for QC.
pub const OBS_ALLELE_REF: u8 = 0;
pub const OBS_ALLELE_ALT: u8 = 1;
pub const OBS_ALLELE_N: u8 = 2;
pub const OBS_ALLELE_OTHER: u8 = 3;

/// One molecule's resolved allele at one variant — the per-molecule view that
/// `BaseCounts` aggregates away.
///
/// Emitted only when observations are requested; the counting path is unchanged. The same
/// molecule observed at two variants in the
/// same call carries the same `molecule_hash`, which is what lets a consumer link alleles
/// across loci (e.g. cis/trans phasing) — gbcms itself does no such linking.
///
/// `molecule_hash` semantics: `hash_molecule(qname, umi)`; in **amplicon mode** the read
/// number is XOR-folded in, so the key is per-read-end rather than per-fragment. Hashes are
/// comparable only *within one call*, under one `umi_tag`/`library_type`.
/// There is deliberately **no `Default` impl**: `min_mapq` has no safe zero. A derived
/// default would report `0`, which is a *real* MAPQ meaning "mapped ambiguously", so a
/// partially-built row (`Observation { .., ..Default::default() }`) would silently claim
/// evidence was badly placed. Omitting the impl makes that fail to compile instead.
// Output only: nothing passes an Observation back into Rust.
#[pyclass(skip_from_py_object)]
#[derive(Debug, Clone)]
pub struct Observation {
    /// Index into the `variants` list passed to the counting call.
    #[pyo3(get)]
    pub variant_index: u32,
    /// Stable molecule identity within this call (see struct docs).
    #[pyo3(get)]
    pub molecule_hash: u64,
    /// 0=REF, 1=ALT, 2=N, 3=OTHER (see the `OBS_ALLELE_*` constants).
    #[pyo3(get)]
    pub allele: u8,
    /// Best base quality supporting the called allele; 0 for N/OTHER (no called allele).
    #[pyo3(get)]
    pub best_qual: u8,
    /// Worst (minimum) MAPQ among the reads that contributed evidence to this molecule.
    ///
    /// Minimum, not best: a molecule is only as trustworthy as its least confidently placed
    /// read, and a consumer weighting evidence by error probability needs the pessimistic
    /// bound. `255` is the SAM spec's "mapping quality unavailable", distinct from `0`,
    /// which is a real value meaning the read mapped ambiguously.
    ///
    /// Exported because the `--min-mapq` filter threshold is not a substitute: it *bounds*
    /// the value without measuring it, and collapsing every molecule to the threshold would
    /// flatten exactly the per-molecule differences a linkage statistic weights by.
    #[pyo3(get)]
    pub min_mapq: u8,
}

#[pymethods]
impl Observation {
    fn __repr__(&self) -> String {
        format!(
            "Observation(variant_index={}, molecule_hash={}, allele={}, best_qual={})",
            self.variant_index, self.molecule_hash, self.allele, self.best_qual
        )
    }
}
