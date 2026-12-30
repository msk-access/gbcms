---
name: counting-engine
description: "Map of the counting core: how check_allele_with_qual routes a read (splice triage, SNV/MNP checks, exact-carrier rule, 50 bp deletion junction judge, CIGAR fallback), key files, and binning. Use when changing engine.rs, carrier.rs, junction.rs or variant_checks.rs, or debugging a count. Fragments: fragment-counting. Filters: read-filters-qc."
---

# Counting Engine Map

What call each read shape gets, and the decision behind it (register RJ-n), is specified in
`docs/reference/read-judgment.md`; how the engine computes it is
`docs/reference/allele-classification.md`. Read those first; this page maps the code. A change
to a call follows `.agents/rules/decision-protocol.md`.

## Dispatch: `check_allele_with_qual` (engine.rs), in order
1. **Splice triage** (`splice_skip_triage`, variant_checks.rs): a CIGAR `N` spanning every
   discriminating position gives `no_coverage`; the read is left out of DP/DPF.
2. **`window::allele_kind(ref, alt)`** picks the route from the alleles, never from the
   `variant_type` label: Snv, Mnp, Insertion, Deletion or Complex.
3. **SNV** → `check_snp`. **MNP** → `check_mnp` (masked per position, no alignment); an MNP
   read with an indel or clip at the block takes the complex route (6).
4. **Pure insertion, and a pure deletion step 5 does not take** → the exact-carrier rule (`by_bases` →
   `carrier::classify`): a read counts when its own bases carry the allele.
5. **Prepared deletion of 50 bp or more** (`junction::judges`, `LONG_DELETION`) →
   `junction::classify`: the read's bases at the POS breakpoint, however the aligner wrote
   the gap.
6. **Complex** (delins, Del+SNV, an insertion that changes the anchor) → `classify_complex`,
   which is the exact-carrier rule too.
7. **Residual fallback.** Only where a rule cannot judge (no prepared reference, or one
   without the event's flank) do the CIGAR checks run: `check_insertion`, `check_deletion`,
   `check_complex` (windowed scan, edit distance, then "Phase 3": WFA triage, then PairHMM or
   Smith-Waterman). Such reads set `carrier_fallback` and are counted and warned once per
   variant. The fallback decides essentially no reads: Phase 3 decided 0 of ~4M read calls
   on every runnable arm (#265).

The `read call` trace line names the deciding rule (`deciding_rule`: `exact_carrier`,
`junction`, `carrier_fallback`, `alt_by_bases`, ...).

## Key files (`rust/src/counting/`)
- `engine.rs`: binning (`build_genomic_bins`), the shared read loop, dispatch, fragment
  resolution, ASJD, per-transcript counts; `ref_needs_the_window` / `alt_needs_the_window`.
- `carrier.rs`: the exact-carrier rule, the neighbouring-change guard (`Guard`,
  `tells_others_aligned`), `sibling_by_bases`. `junction.rs`: the long-deletion judge.
- `window.rs`: `allele_kind`, read/guard/discrimination windows, informative-read tests.
- `observed.rs`: `observed_allele` (the OBSERVED_ALLELE diagnostic; changes no count).
- `variant_checks.rs`: the CIGAR checks and windowed scans. `utils.rs`: `ClassifyResult`,
  `ClassifyPhase`, haplotype and masked-compare helpers.
- `alignment.rs` (SW), `pairhmm.rs`, `pangenome.rs`, `wfa_router.rs`. The CLI default
  backend is `pairhmm`; all backends and the WFA fast path share one base-quality gate.

## Binning (AGENTS.md invariant 1; `architecture.md` §"Binning invariance")
Variants group into bins of at least `BIN_WINDOW` (10 kb) and at most `BIN_MAX_VARIANTS`
(200); each bin read once (a BAM by the regions its rows read, `fetch_regions`; a CRAM whole),
rayon over bins (`build_genomic_bins`). Bin geometry is
performance only, so each bin's fetch must hold every member's full read window, anchor
included, and its guard window (`window::guard_window`). A co-annotated sibling's ALT read is
not REF for this row, and a tie between rows is neither row's AD (RJ-5).

## Listed alleles at the site (RJ-25, 2026-11-02; both paths)
- Every listed allele whose span meets the ALT's site is another allele, always
  (`carrier::meets_site`, the judge's `meets`): no floor of fragments. Unlisted alleles keep
  the presence test (`carrier::is_found`). A listed allele is a candidate where it differs
  inside the window the event's own windows hold (`Event::flank`: one base each side of a pure
  indel, two otherwise), not the wider span the found alleles are read over (2026-11-03).
- A REF read is told only from the REF-length alleles it reaches (`carrier::contesting_others`
  over `reached_others`, `tells_others_aligned` for MNPs); one past its end does not contest it;
  reached and not told is neither. Reach is measured on the allele's difference before the guard's
  masks (`Windows::ref_unmasked`): a mask hides a base from the windows, not from a read that
  spans it (2026-11-03). Stopgap tied to #418: a found allele's background bases are left out of its reach only where the allele also differs at an unmasked base inside X's window; where its only differences inside the window are masked, those differences are its reach. Without it HG002 c246 INS 1-9 gets 185 true-ALT reads called REF against develop's 182, because the allele's one unmasked difference lies outside the window. It goes when #418 is fixed.
- An SNV row where the input lists an indel or delins whose span meets its site is counted by the
  sequence judge also under the rules (`Variant::judge_routed`, set by prep:
  `normalize::engine::assign_judge_routing`, `meets_snv_site`; the count engine's `judge_of`).
  `check_snp` reads one base and weighs no listed length-changing allele. MNV rows stay on the
  rules.
- Under the judge (routed SNV rows too) a neighbour (a context) does not hold back a read that REF
  fits as well as any allele: it is REF unless another allele ties REF with no neighbour or beside
  the neighbours REF needs, or beats it beside some set of neighbours; past about 400 sets weighed
  the tie stays (2026-12-25; `judge/decide.rs`, `score_states`).
- A delins replacing 50 REF bases or more has a core, 4 bases in from both ends
  (`window::delins_core`, `window::in_core`; the judge's `deleted_core`): a substitution there
  is a context of REF's molecules.
