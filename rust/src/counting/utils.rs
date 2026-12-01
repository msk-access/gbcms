//! Utility functions for the counting engine.
//!
//! Contains variant-specific helpers (classification types, haplotype
//! construction, masked sequence comparison) and re-exports of shared
//! BAM utilities (`find_read_pos`, `median_qual`, `ref_end`) from `shared::bam_utils`.

use log::trace;

use crate::types::Variant;

// Re-export shared BAM utilities so existing `super::utils::*` imports work.
pub use crate::shared::bam_utils::{find_read_pos, median_qual, ref_end, soft_clips};

/// Minimum number of usable (base-quality ≥ `min_baseq`) read bases required to
/// attempt allele classification. Below this, there is too little high-quality
/// signal to discriminate REF from ALT, so every backend returns "neither" rather
/// than risk a call driven by one or two bases. Shared by the Smith-Waterman,
/// PairHMM, and WFA fast-path classifiers so the usable-base gate is identical
/// across alignment backends (the "one quality contract" invariant).
pub const MIN_USABLE_BASES: usize = 3;


/// Which classification phase resolved a read's allele assignment.
///
/// Used by `ClassifyResult` to track where in the multi-phase pipeline
/// each read was classified. Phases are ordered by computational cost
/// (cheapest first).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClassifyPhase {
    /// Phase 0: Direct CIGAR pattern match (SNPs, structural indels).
    ///
    /// NOTE: This phase name predates the `ClassifyResult::is_structural`
    /// flag. `phase == Structural` does NOT imply `is_structural == true`.
    /// The phase indicates WHERE classification happened (CIGAR walk);
    /// the flag indicates WHETHER a CIGAR I/D op directly confirmed the
    /// allele. SNPs classified at Phase 0 have `phase == Structural`
    /// but `is_structural == false`.
    Structural,
    /// Phase 1: CIGAR-based sequence reconstruction + exact comparison
    CigarRecon,
    /// Phase 2: BQ-masked sequence comparison (tolerates low-quality bases)
    MaskedCompare,
    /// Phase 2.5: Levenshtein edit distance tiebreaker
    Levenshtein,
    /// Phase 3: Haplotype alignment (Smith-Waterman or PairHMM)
    Alignment,
}

/// Result of per-read allele classification.
///
/// Replaces the raw `(bool, bool, u8)` tuple to carry phase provenance,
/// enabling per-variant phase usage statistics.
///
/// `partial_match_count` tracks the number of discriminating positions where
/// the read matches ALT, even when the read doesn't fully match (ThirdAllele
/// or LowQuality). Used for `any_alt`/`partial_alt` diagnostic counting.
/// For SNPs and indels, this is always 0 (partial matching is MNP/complex-specific).
///
/// `has_n_base` signals that the read carried an N base at ≥1 discriminating
/// position. Used by the engine to accumulate `n_count` for duplex masking
/// QC (follows bam-readcount's explicit N separation model).
///
/// `has_nearby_evidence` signals that the checker found structural evidence of
/// the variant (e.g., right-length INDEL with wrong sequence, non-zero ALT
/// alignment score) but the final classification was REF or neither. Consumed
/// by the engine to increment `partial_alt`/`any_alt` even for binary `is_ref`
/// returns, enabling the `PARTIAL_DOMINANT` diagnostic flag to explain cases
/// like PAX5 insertions where DMP over-counts by ignoring allele specificity.
#[derive(Debug, Clone, Copy)]
pub struct ClassifyResult {
    pub is_ref: bool,
    pub is_alt: bool,
    pub qual: u8,
    pub phase: ClassifyPhase,
    /// Number of discriminating positions matching ALT (0 for full REF/ALT matches).
    /// Non-zero when a read partially matches ALT but isn't a full match (MNP/complex).
    pub partial_match_count: u8,
    /// Whether this read had an N base at ≥1 discriminating position.
    /// Used by engine to accumulate BaseCounts::n_count for duplex masking QC.
    pub has_n_base: bool,
    /// Whether the checker found structural evidence of the variant but the
    /// final classification was REF or neither. Set by:
    /// - `check_insertion`/`check_deletion`: right-length INDEL, wrong sequence
    ///   (Phase 3 arbitrates; the flag is kept on non-ALT results)
    /// - `check_insertion`/`check_deletion`: WRONG-length pure indel at/near
    ///   the anchor — a distinct allele in the same tract, resolved without
    ///   Phase 3 (`neither_with_nearby`; REF with this flag in unique context)
    /// - `check_complex` Levenshtein: ALT edit distance close to REF
    /// - `classify_by_alignment`: ALT alignment score close to REF
    /// - the exact-carrier rule: a read holding the windows, carrying neither
    ///   allele, closer to ALT
    ///
    /// Consumed by engine to increment `partial_alt`/`any_alt`.
    pub has_nearby_evidence: bool,
    /// Whether this classification came from structural CIGAR evidence.
    ///
    /// Set `true` on ALT returns from `check_insertion` (I op found) and
    /// `check_deletion` (D op found), and on `check_deletion`'s
    /// span-aligned REF testimony (full deleted span covered by M ops with
    /// the anchor spliced out — coverage IS the evidence there). NOT set on
    /// ordinary REF returns (absence of an I/D op is the aligner's default,
    /// not counter-evidence) or Phase 3 alignment returns (probabilistic,
    /// not direct CIGAR).
    ///
    /// Used by `FragmentEvidence::resolve()` to prioritize structural
    /// INDEL evidence over base-quality comparisons. When one read in a
    /// fragment has `is_structural=true` ALT and the other has non-structural
    /// REF, the structural ALT wins unconditionally — the quality comparison
    /// is meaningless because both measure anchor BQ, not INDEL confidence.
    pub is_structural: bool,
    /// Whether the read observes the locus at all. `false` from the
    /// splice-skip triage (and for a record without bases): a CIGAR `N`
    /// (RefSkip) asserts spliced-out reference over the variant's
    /// discriminating span, so the read has no aligned bases there and
    /// cannot distinguish REF from ALT. The engine
    /// excludes such reads from DP and fragment depth entirely (they are not
    /// "neither at the locus"; they are not at the locus). At skipped
    /// positions this matches samtools pileup's zero coverage exactly; at an
    /// anchor-preserved deletion it is deliberately stricter — a read whose
    /// M ends on the anchor base and splices over the deleted span WOULD be
    /// counted by pileup at POS, but it carries no information about the
    /// event, and keeping it in DP would deflate VAF with unobservant reads.
    pub covers_locus: bool,
    /// Whether an MNP ALT call read every discriminating base (none masked
    /// for base quality, none N). Set by the MNP dispatch, and by the
    /// exact-carrier rule for MNP reads it judges (every window base read);
    /// false for every other variant type and for MNP reads the previous
    /// complex classifier judges. Accumulated into `BaseCounts::mnp_confirmed_alt`.
    pub mnp_confirmed: bool,
    /// The exact-carrier rule decided this read (REF or ALT) from its own bases,
    /// soft-clipped ones included, every one inside the read's fragment (clipped
    /// bases past the fragment end are adapter), and the fragment is well
    /// defined. Such a read counts although its aligned span stops short of the
    /// variant position; the engine admits it in DNA only.
    pub clip_admissible: bool,
    /// The exact-carrier rule decided this read (REF or ALT) from windows read
    /// from the right flank (an RNA exon edge cuts the left one). Both alleles'
    /// molecules hold those windows from the same starts, one starting inside the
    /// longer allele included, so the engine counts such a read although it does
    /// not overlap the variant position, in either mode.
    pub read_from_right: bool,
    /// Whether the PairHMM backend's pangenomic haplotype matrix could not
    /// evaluate this read (reference context missing, or not containing the
    /// variant), so it was scored by the Smith-Waterman fallback — or, where SW
    /// cannot run either, left NEITHER. Never set under the explicit SW
    /// backend, where SW is the chosen scorer. Counted per variant (DP reads
    /// only) as `BaseCounts::sw_fallback_reads`.
    pub sw_fallback: bool,
    /// Whether the read cannot tell the alleles apart. Set when a REF call on a
    /// pure indel is withdrawn because the read spans neither informative window
    /// (`ref_needs_the_window`); when an ALT call on a pure indel is withdrawn
    /// because the read spans neither ALT-side window and its own bases fit both
    /// alleles or could not be judged (`alt_needs_the_window`); and by the
    /// exact-carrier rule for a read that holds no window pair or is spliced
    /// through the event. Such a read counts toward depth only. The sibling REF
    /// guard still checks it (a sibling's allele it carries is partial evidence
    /// here), and a fragment whose reads are all like this is left out of the mFSD
    /// classes.
    pub uninformative: bool,
    /// A REF call withdrawn because the read reaches another allele of REF's length at the
    /// locus and tells REF from it by no base (RJ-25; an allele past the read's end does not
    /// count): that allele or REF. The sibling REF guard still
    /// checks it, so a co-annotated sibling's allele it carries is partial evidence
    /// here (RJ-5).
    pub ref_untold: bool,
    /// An ALT call on a pure indel withdrawn because the read spans neither
    /// ALT-side window and its bases could not be judged: no prepared reference
    /// holds the event (an unprepared variant), or the deciding base lies past the
    /// prepared reference's end. Counted per variant (DP reads) and warned once,
    /// so the loss is never silent.
    pub alt_unjudged: bool,
    /// The exact-carrier rule could not judge this read (the prepared reference
    /// does not hold the event with its flank) and the previous complex
    /// classifier did. Counted per variant (DP reads) and warned once.
    pub carrier_fallback: bool,
    // Which rule decided the read, tallied per variant and per pass
    // (`DecisionTally`); they change no count.
    /// A REF call withdrawn: the read spans neither informative window.
    pub ref_withdrawn: bool,
    /// An ALT call withdrawn: the read spans neither ALT-side window and its
    /// bases fit both alleles or could not be judged (`alt_unjudged`).
    pub alt_withdrawn: bool,
    /// An ALT call kept because the read's own bases tell the alleles apart,
    /// though it spans neither ALT-side window.
    pub alt_by_bases: bool,
    /// The exact-carrier rule judged the read.
    pub carrier_judged: bool,
    /// The junction judge (a deletion of 50+ bp at its POS breakpoint) judged the read.
    pub junction_judged: bool,
    /// The haplotype judge's ALT call at a substitution, on a read that also spells whole
    /// a co-listed row holding the row's change (an MNV beside its component SNV): one
    /// bit per such row, in `judge::listed_holders` order. Diagnostic only (MNV_SHARED).
    pub spells_listed: u32,
    /// The haplotype judge's ALT call on a read that also spells whole an allele at the
    /// row's site that is the row's ALT with listed neighbours (a delins that is two
    /// listed deletions together, RJ-28's indel twin): one bit per such allele, in the
    /// site's order (`judge::Site::x_spellings`, the first 64); the engine names the
    /// listed ones. Diagnostic only (INDEL_SHARED).
    pub spells_listed_indel: u64,
    /// The haplotype judge found the read's bases fit none of the row's candidate
    /// sequences (REF, ALT, the other alleles at its site, with every context) within ten
    /// confident mismatches, whether or not the fit rule made it depth only. Diagnostic
    /// only (UNEXPLAINED_READS).
    pub fits_none: bool,
    /// A read the haplotype judge holds back (depth only, or another allele) that ties ALT
    /// with listed rows (RJ-34): their indices into `Variant::reach_rows`, `u16::MAX` in the
    /// slots left. Diagnostic only (TIED_WITH).
    pub tied_listed: [u16; 4],
    /// A read the haplotype judge holds back that fits a listed allele at the row's site
    /// better than ALT and REF: its index into `Variant::reach_rows`, `u16::MAX` where none.
    /// Diagnostic only (OBSERVED_ALLELE / COEXISTING_ALLELE).
    pub fits_listed: u16,
    /// An ALT call over a window a run grew, left depth only because the base past the run is
    /// masked (RJ-36): its confident bases fit the ALT as far as they go, so it is no REF's for a
    /// sibling row's guard (RJ-25's tie rule).
    pub grown_masked: bool,
    /// An MNV's read whose gaps change the length of a run beside the block, with no base it reads
    /// telling the allele as it is from the one with the run changed (RJ-36): depth only by its own
    /// bases, with its block's own call. The engine gives it its mate's call where the mate is
    /// another allele, or the block's call where the mate's is the same (RJ-36's mate rule).
    pub run_untold: Option<RunUntold>,
    /// An MNV's read whose gaps change the length of a run beside the block, told by a base it reads
    /// (another allele, RJ-36): its block's own call. A sibling row's REF guard reads it: a read whose
    /// block is the MNV's ALT carries the MNV's change by its own bases, wherever the alignment put them.
    pub other_run_block: Option<RunUntold>,
}

/// The block's own call of an MNV's read whose bases tell neither run length
/// ([`ClassifyResult::run_untold`]): REF or the ALT where its block's bases make that call and
/// tell it from every other allele of its length (RJ-25), else none.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RunUntold {
    /// The block's bases make no REF or ALT call.
    NoCall,
    /// The block's bases are REF's.
    Ref,
    /// The block's bases are the ALT's; with whether every base where the alleles differ was read
    /// confidently as the ALT's (`mnp_confirmed`).
    Alt(bool),
}

impl ClassifyResult {
    /// Create a new ClassifyResult with no partial match evidence.
    #[inline]
    pub fn new(is_ref: bool, is_alt: bool, qual: u8, phase: ClassifyPhase) -> Self {
        Self { is_ref, is_alt, qual, ..Self::neither(phase) }
    }

    /// Neither REF nor ALT — read didn't classify (e.g., no coverage, low quality).
    #[inline]
    pub fn neither(phase: ClassifyPhase) -> Self {
        Self {
            is_ref: false,
            is_alt: false,
            qual: 0,
            phase,
            partial_match_count: 0,
            has_n_base: false,
            has_nearby_evidence: false,
            is_structural: false,
            covers_locus: true,
            mnp_confirmed: false,
            clip_admissible: false,
            read_from_right: false,
            sw_fallback: false,
            uninformative: false,
            ref_untold: false,
            alt_unjudged: false,
            carrier_fallback: false,
            ref_withdrawn: false,
            alt_withdrawn: false,
            alt_by_bases: false,
            carrier_judged: false,
            junction_judged: false,
            spells_listed: 0,
            spells_listed_indel: 0,
            fits_none: false,
            tied_listed: [u16::MAX; 4],
            fits_listed: u16::MAX,
            grown_masked: false,
            run_untold: None,
            other_run_block: None,
        }
    }

    /// Neither REF nor ALT, and the read carried an N base at the variant position.
    /// Used by check_snp when the base is N — separates N-masked reads from true
    /// third-allele or low-BQ reads for diagnostic counting (BaseCounts::n_count).
    #[inline]
    pub fn neither_n(phase: ClassifyPhase) -> Self {
        Self { has_n_base: true, ..Self::neither(phase) }
    }

    /// Neither REF nor ALT, but with partial ALT evidence at some positions.
    /// Used by MNP ThirdAllele/LowQuality paths and check_complex partial paths
    /// to report partial matches for `any_alt`/`partial_alt` diagnostic counting.
    /// `has_n`: true if the read had N at ≥1 discriminating position.
    #[inline]
    pub fn neither_with_partial(phase: ClassifyPhase, partial_count: u8, has_n: bool) -> Self {
        Self { partial_match_count: partial_count, has_n_base: has_n, ..Self::neither(phase) }
    }

    /// Neither REF nor ALT, with structural nearby evidence: the CIGAR proved
    /// an indel exists at/near the anchor but of the WRONG length — for a pure
    /// indel that is a distinct allele in the same tract (slippage ladder),
    /// not the reference and not the queried ALT. Consumed by the engine to
    /// increment `partial_alt`/`any_alt` (PARTIAL_DOMINANT diagnostics).
    /// The anchor quality is carried with it; fragment consensus ignores the qual
    /// of neither results, and the N class comes from `has_n_base`, not from qual.
    #[inline]
    pub fn neither_with_nearby(qual: u8, phase: ClassifyPhase) -> Self {
        Self { qual, has_nearby_evidence: true, ..Self::neither(phase) }
    }

    /// Shorthand for REF classification.
    #[inline]
    pub fn is_ref(qual: u8, phase: ClassifyPhase) -> Self {
        Self { is_ref: true, qual, ..Self::neither(phase) }
    }

    /// Shorthand for ALT classification.
    #[inline]
    pub fn is_alt(qual: u8, phase: ClassifyPhase) -> Self {
        Self { is_alt: true, qual, ..Self::neither(phase) }
    }

    /// Shorthand for structural ALT classification (CIGAR I/D op match).
    ///
    /// Used by `check_insertion` and `check_deletion` when a matching
    /// CIGAR operator directly confirms the ALT allele. The `is_structural`
    /// flag enables `FragmentEvidence::resolve()` to prioritize this
    /// evidence over base-quality comparisons.
    #[inline]
    pub fn is_alt_structural(qual: u8, phase: ClassifyPhase) -> Self {
        Self { is_alt: true, qual, is_structural: true, ..Self::neither(phase) }
    }

    /// Structural REF: span-aligned REF testimony at a spliced deletion
    /// locus. The evidence is M-op coverage of the entire deleted span, not
    /// the carried base quality (which BAQ can zero right after the
    /// junction) — `FragmentEvidence` keeps the observation alive in
    /// consensus through `has_structural_ref`.
    #[inline]
    pub fn is_ref_structural(qual: u8, phase: ClassifyPhase) -> Self {
        Self { is_ref: true, qual, is_structural: true, ..Self::neither(phase) }
    }

    /// The read does not observe this locus: a CIGAR `N` (RefSkip) spans the
    /// variant's discriminating positions with no aligned base and no D op
    /// there. The aligner asserts splicing — no evidence for REF or ALT —
    /// and the engine excludes the read from DP/DPF entirely, matching
    /// samtools pileup's zero coverage at skipped positions. Returned by the
    /// splice-skip triage, and by the exact-carrier rule for a record stored
    /// without its bases (SEQ `*`).
    #[inline]
    pub fn no_coverage(phase: ClassifyPhase) -> Self {
        Self { covers_locus: false, ..Self::neither(phase) }
    }

}

/// Build REF and ALT haplotypes from a variant's reference context.
///
/// Shared by both Smith-Waterman (`classify_by_alignment`) and PairHMM
/// (`classify_by_pairhmm`) backends. The haplotypes are constructed by
/// splicing the variant's alleles into the reference context:
///
///   ref_hap = left_ctx + REF_allele + right_ctx  (should equal ref_context)
///   alt_hap = left_ctx + ALT_allele + right_ctx
///
/// Returns `None` if the variant has no `ref_context` or the offset is invalid.
pub fn build_haplotypes(variant: &Variant) -> Option<(Vec<u8>, Vec<u8>)> {
    let ref_context = variant.ref_context.as_ref()?.as_bytes();
    let offset = (variant.pos - variant.ref_context_start) as usize;
    let ref_len = variant.ref_allele.len();

    if offset + ref_len > ref_context.len() {
        trace!(
            "build_haplotypes: offset {} + ref_len {} exceeds context len {}",
            offset, ref_len, ref_context.len()
        );
        return None;
    }

    let left_ctx = &ref_context[..offset];
    let right_ctx = &ref_context[offset + ref_len..];

    let ref_hap: Vec<u8> = left_ctx
        .iter()
        .chain(variant.ref_allele.as_bytes())
        .chain(right_ctx.iter())
        .copied()
        .collect();

    let alt_hap: Vec<u8> = left_ctx
        .iter()
        .chain(variant.alt_allele.as_bytes())
        .chain(right_ctx.iter())
        .copied()
        .collect();

    Some((ref_hap, alt_hap))
}

/// Masked comparison against two alleles simultaneously.
///
/// Masks out bases with quality below `min_baseq` OR N bases (uninformative),
/// then counts mismatches against both `allele_a` and `allele_b` on the
/// remaining reliable bases only.
///
/// Returns `(mismatches_a, mismatches_b, reliable_count)`.
pub fn masked_dual_compare(
    recon: &[u8],
    quals: &[u8],
    allele_a: &[u8],
    allele_b: &[u8],
    min_baseq: u8,
) -> (usize, usize, usize) {
    let mut mm_a = 0;
    let mut mm_b = 0;
    let mut reliable = 0;

    for (i, &base) in recon.iter().enumerate() {
        // Mask: low quality OR N base (uninformative, e.g. duplex masking)
        if quals[i] < min_baseq || base == b'N' || base == b'n' {
            continue;
        }
        reliable += 1;
        let b = base.to_ascii_uppercase();
        if b != allele_a[i].to_ascii_uppercase() {
            mm_a += 1;
        }
        if b != allele_b[i].to_ascii_uppercase() {
            mm_b += 1;
        }
    }

    (mm_a, mm_b, reliable)
}

/// How many of `bases` can be read: not N and at or above `min_baseq`, the mask
/// `masked_single_compare` applies. An insertion's ALT needs one of the read's own
/// inserted bases readable; length alone is not its sequence.
pub fn readable_bases(bases: &[u8], quals: &[u8], min_baseq: u8) -> usize {
    bases
        .iter()
        .zip(quals)
        .filter(|&(&b, &q)| q >= min_baseq && b != b'N' && b != b'n')
        .count()
}

/// Masked comparison against a single allele.
///
/// Masks out bases below `min_baseq` OR N bases (uninformative), then counts
/// mismatches on reliable bases. Any mismatch on a reliable base means no match.
///
/// Returns `(mismatches, reliable_count)`.
pub fn masked_single_compare(
    recon: &[u8],
    quals: &[u8],
    allele: &[u8],
    min_baseq: u8,
) -> (usize, usize) {
    let mut mismatches = 0;
    let mut reliable = 0;

    for (i, &base) in recon.iter().enumerate() {
        // Mask: low quality OR N base (uninformative, e.g. duplex masking)
        if quals[i] < min_baseq || base == b'N' || base == b'n' {
            continue;
        }
        reliable += 1;
        if !base.eq_ignore_ascii_case(&allele[i]) {
            mismatches += 1;
        }
    }

    (mismatches, reliable)
}
