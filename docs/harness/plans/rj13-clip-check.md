# RJ-13 at substitution rows: are reads whose soft clip holds the site real evidence? (clip check)

Status: research, 2026-12-13 · a count question: it follows `.agents/rules/decision-protocol.md` · base develop
6d280102 (the current code) and 44b02197 (batch680's traced arms) · parents: `335-hybrid.md` §5 and §8 (the
hybrid by type, rejected by the operator on 2026-12-13), #304 (clip admission decided 2026-10-26), #331, #333.
No count changes on this page: it measures and ends with options.

## 1. The question

At 29% of the tier's plain SNV rows (an SNV with no other listed row within 150 bp) the rules path and the
sequence judge differ (`335-hybrid.md` §5). Nearly all the added reads are reads whose soft clip holds the site:
the judge counts their bases there (RJ-13), the rules path never reads a clipped base. If those reads are real
evidence of the molecule's base at the site, the rules path is the one that misses a decided rule. If they are
not, RJ-13 is wrong for every row type (the judge admits clips by one rule) and the judge must change, not be
routed around.

Second question: about 1,100 plain SNV rows move from REF to neither under the judge, and no switch measured so
far moves them (§5 item 2 there). Which rule moves them?

## 2. What is decided and what was measured before (read before any option)

- **RJ-13** (decided 2026-10-02): soft-clipped bases inside the fragment are the read's own bases, judged by the
  same rules; an RNA read's clips are not evidence (RJ-18).
- **RJ-10** (2026-10-02): bases past the fragment end of an inward-facing pair are adapter and are hard-clipped
  before counting. The judge admits a clip only where every base its alignment places lies inside the fragment
  (`judge/decide.rs`, the admission block): an unpaired read, or a pair not facing inward, admits no clip.
- **RJ-16, RJ-26:** a call needs one confident base's worth of evidence; one mismatch on one read costs both
  alleles alike. **RJ-29, RJ-33:** the allele comes from the read's bases against every candidate sequence; only
  the aligner's doubt (MAPQ, XS ≥ AS) can take a read out. **RJ-37:** a call reads every input of the record.
- **#304, C52 (decided 2026-10-26): admit clipped carriers at SNV and MNV rows**, with the measurement switch
  `GBCMS_JUDGE_CLIPSUB` kept (`admit`, the default; `off`; `anchored:N`, a clip only where it holds N confident
  bases past X's telling bases that match the called haplotype; `clean:N`, as anchored with no confident
  mismatch among the clip's other bases). The evidence then (HG002 phased truth, rows of the #246, TR and
  substitution arms, not isolated SNVs): clip-admitted reads right 2,585, wrong 74 after truth v2 (2.6%);
  `clean:0` 1.3% wrong with 21% fewer right reads; het MNV VAF median 0.435 (admit) against 0.391 (off), het
  SNV 0.484 against 0.480. Left open: `clean:0` "to be settled with the patient oracle".
- **2026-11-10** (the read-by-read check, `judge680/rbr/STATE.md`): at the 58 SNV rows the judge lifts above the
  sign-out, 553 of 569 clipped ALT reads carry an ALT-haplotype marker; the reviewer named a mechanism risk at
  the other rows (1,133 clip ALT reads at 1,612 rows; a third-base control estimated about 12% chance matches) and
  a settling test with the matched normals, admit against off. Not run since.
- **RNA, the same class (#333, D1, 2026-11-22):** clip admission was taken out of the RNA judge's candidate set.
  HG002 RNA: missed ALT −96, false ALT +133; FORTE: −16, +1,299; 90% of the false credits came through an end
  clip of 1 to 5 bases (STAR clips a mismatching read end). Under the protocol (§3, one class, one decision), the
  DNA answer here and RNA's must be stated together; DNA may differ only where its reads differ (the aligner's
  clip rule, exon overhangs).
- **REJ-20261013-002** (C43 hybrid, rejected): keep the CIGAR checks and let bases overrule only disagreeing or
  clipped reads; vetoed as two rules per read. Any option that keys a rule on the clip must answer it.
- **Hybrid facts** (`335-hybrid.md` §5, measured 2026-12-13): tier plain SNV rows 15,088, 70.55% identical;
  with `GBCMS_JUDGE_CLIPSUB=off` 86.18% identical, depth higher 0, ALT higher 41. No truth set held a differing
  plain SNV row (HG002's sets are indel sites; the ACCESS normals' 20 plain SNVs are identical).

## 3. Why a read end is clipped

A local aligner clips a read end where the end scores below the clip penalty. Under BWA-MEM's defaults (match 1,
mismatch 4, clip penalty 5) one mismatch alone (−4) does not pay for a clip, so a clipped tail that holds an SNV
site holds at least one more difference (a second mismatch, an indel or foreign sequence). Two consequences
follow, and the measurements test both:
- **ALT reads are clipped more than REF reads.** A carrier needs one more difference near its end to be clipped;
  a REF read needs two. A counter that drops clipped reads loses ALT reads near read ends (reference bias).
- **A clipped tail is enriched for errors.** The clip is there because the tail differs, so its base at the site
  is more often an error than an aligned base at the same quality.
Which effect wins decides whether the reads are evidence. STAR (RNA) and ABRA2 (IMPACT, ACCESS) clip by their own
rules (the survey, §7).

## 4. Measurements and their bars (fixed 2026-12-13, before any number below was read)

### M1. Truth A: HG002, isolated SNVs (public; `giab/clip13/`)

**Rows** (GRCh38; v5.0q; autosomes; inside the smvar benchmark BED; no other truth variant within 30 bp; rows at
least 300 bp apart, so each is a plain SNV row): A-het, phased het SNVs (`0|1`, `1|0`), truth VAF 0.5; A-hom,
hom-ALT SNVs (`1|1`), truth 1.0; A-ref, positions with no truth variant within 30 bp, a seeded random non-REF base
as ALT, truth 0. Up to 4,000, 3,000 and 4,000 rows, seeded. Slices of the DeepVariant case-study BAM (bwa-mem, no
realignment, 151 bp, 35x) at site ± 170 bp, so reads clipped over the site are fetched.

**Arms** (build `src_s3cmt`, the code of develop 6d280102; `--min-baseq` 20 unless named): rules; judge `admit`
(traced, plain trace); judge `off`; `anchored:1`, `anchored:3`, `anchored:5`; `clean:0`, `clean:3`. Sweep:
rules, `admit` and `off` at `--min-baseq` 10 and 30 (HG002's qualities are binned 2, 11, 25, 37, so 0 equals 10).
Control: `admit` on `src_dev44b0` equals `src_s3cmt` on every row.

**Read truth.** A-ref: REF; A-hom: ALT; A-het: the mate's own aligned confident base at the site where the mate
holds it (one molecule), else undecided. Any third base is wrong everywhere. The read's base is its own base at
the site, placed contiguously from its aligned edge (bases only, no aligner score).

**Figures per stratum and arm:** VAF = AD/(RD+AD) per row: mean signed (VAF − truth) and mean |VAF − truth|;
A-ref rows with ALT ≥ 2; right and wrong REF/ALT calls among clip-admitted reads and among aligned reads at the
same rows; the ALT share by the site's distance from the read end (clip included), 0-4 against 10+ bases.

### M2. Truth B: patient rows (local; aggregates only)

**Rows:** batch680's tier plain SNV rows (the hybrid's class), one run per BAM and row set (the `mfsd_*`,
`mq0_*`, `sw`, `vcf` and `cohort` runs repeat a BAM and are left out). Strata: IMPACT tumour, IMPACT normal, ACCESS
duplex, ACCESS simplex; differing rows (judge against rules) and all plain SNV rows.

**Arms** (build `src_dev44b0`, develop 44b02197, as the hybrid's attribution): `rules`, `judge`,
`judge_clipsub_off` (existing, traced); new tier arms `judge_clipsub_anc1`, `_anc3`, `_anc5`, `_clean0`,
`_clean3` (traced, as batch680 runs every arm).

**Per-read checks** (the reads the judge admits by a clip, from its `judge clipsub` lines, against the aligned
reads of the same rows; the read's base placed contiguously from its aligned edge; BAM slices read in place):
1. **Mate concordance:** pairs where one read holds the site in its admitted clip and the mate holds it aligned
   at a confident base; baseline, pairs where both hold it aligned and confident.
2. **Third-base control:** the share of confident site bases that are neither REF nor ALT, clipped against
   aligned. Errors spread over three bases, so wrong ALT among REF molecules' reads ≈ third bases / 2 (an
   estimate: errors are not uniform).
3. **Anchoring:** the clip's other bases against the reference placed contiguously: confident mismatches
   besides the site, an adapter start (`AGATCGGAAGAGC`, 10 of its first 13 bases), an SA tag.
4. **Oracle v3** (`sp_tools/oraclev3/xoracle_v3.py`, at the run's `--min-baseq`) on the differing rows: its
   label against the judge's call for each clip-admitted read.
5. **End-distance symmetry:** the ALT share of counted reads by the site's distance from the read end, 0-4
   against 10+ bases, `admit` against `off`.

**Not here:** WES (no plain SNV row in the `wes` set), the ACCESS normals of `across` (20 plain SNV rows, all
identical), RNA (the judge refuses RNA; D1 above).

### M3. The REF-to-neither rows

From batch680's traced `rules` and `judge` logs (develop 44b02197): at tier plain SNV rows where the judge's REF
is lower, the reads the rules call REF and the judge does not; per read, the judge's best scores, its trace lines,
and the record's features (CIGAR near the site, clip, base quality, MAPQ, copies). Then one traced run of
`src_s3cmt` on 3 such runs to check the same reads move on the current code. Read lines may be shown, never names.

### Bars and the reading (fixed before the read)

**E (error rate):** per stratum, the wrong-call rate of clip-admitted reads (M1: by truth; M2: mate discordance,
and third bases / 2 as the estimated wrong ALT) against aligned reads at the same rows:
- **E1, as real as aligned:** clipped rate ≤ max(2 × aligned rate, aligned rate + 1 point).
- **E2, real but error-enriched:** above E1, and clipped calls right ≥ 90%.
- **E3, not evidence:** clipped calls right < 90%, in a stratum, or in a class of clips an option can name.
A stratum with fewer than 20 clip-admitted reads is reported, not read.

**V (VAF, M1):** an option moves VAF only past 0.5 points of mean |VAF − truth| (the harness' noise floor).

**O (option against `admit`):** an option is better if it removes at least half of `admit`'s wrong clip reads
and keeps at least 80% of its right ones (M1 truth; M2 mate-concordant reads), with V no worse.

**Reading:**
- E1 on M1 and M2 → **K**, keep RJ-13 as it is; the rules path's gap closes when the judge is the default.
- E2, and an option passes O → **N**, narrow RJ-13 to that option, for every row type (the judge admits clips
  by one rule), measured on MNV and indel rows before any build.
- E2, and no option passes O → K and **X** (clips out at substitution rows) go to the operator with the measured
  exchange (right reads gained per wrong read added) and V; the protocol's §6 search for a better rule first.
- E3 anywhere → RJ-13 does not hold for that kind of clip; the fix is in the judge for every row type.
- **M3:** a rule is named when one code path explains at least 80% of the moved reads in at least 10 runs; the
  rest are listed by count.

## 5. What this cannot see

- HG002 is bwa-mem without realignment: ABRA2 rewrites IMPACT and ACCESS alignments and clips by other rules;
  cfDNA consensus reads have other error rates. M2 covers those, without genotype truth.
- Tumour truth: no sign-out read here (cBioPortal is out of bounds). Mate concordance needs fragments short
  enough for both mates to hold the site.
- The third-base control assumes errors spread evenly over the three other bases.
- The oracle places the clip contiguously, as the judge does; it checks placement, not whether a base is an error.

## 6. Results

(Filled after the runs; the first read of each arm is logged in batch680's `READS.tsv`.)

## 7. Survey: soft-clipped bases at an SNV in other tools

(Filled from the survey.)

## 8. Options for the operator

(Filled after §6.)
