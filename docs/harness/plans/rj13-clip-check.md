# RJ-13 at substitution rows: are reads whose soft clip holds the site real evidence? (clip check)

Status: decided 2026-12-13: option K, RJ-13 kept as it is · a count question: it follows `.agents/rules/decision-protocol.md` · base develop
6d280102 (the current code) and 44b02197 (batch680's traced arms) · parents: `335-hybrid.md` §5 and §8 (the
hybrid by type, rejected by the operator on 2026-12-13), #304 (clip admission decided 2026-10-26), #331, #333.
No count changes on this page: it measures, sets out options (§8) and records the decision (§9).

**In short.** The clipped reads the judge admits at SNV rows are real evidence with a small excess of errors:
240 of 242 right on HG002, about 98% right on the patient rows (E2 by the strictest measure), no class below 90%.
No narrowing passes its bar on both truth sets, and turning clips off at substitution rows removes about 56 right
reads per wrong one (and 8% of MNV ALT reads). The measurements favour keeping RJ-13 (option K, §8), decided on
2026-12-13 (§9). The REF-to-neither reads are the judge's decided margin (§6 M3), not a clip effect.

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
- Oracle v3 was not run (M2 check 4): its scripts are tied to the #304 truth rows and an old scratchpad layout.
  For an isolated plain SNV its label is the read's base placed contiguously from its aligned edge, which the
  per-read check reads directly; the judge's credited calls disagree with that base on 17 of 3,932 admitted reads.
- The mate check cannot see damage made before amplification (both mates copy one molecule); the end-distance
  check is the measure for that, and it cannot tell a damaged base from a real low-VAF one at C>T rows.
- ACCESS is not split by collapser generation: it holds 42 admitted reads in all.
- Not covered by M2: WES (no plain SNV row in the set), WGS other than HG002, unpaired reads (the judge admits
  no clip there, RJ-10). RNA is out by D1 (#333).

## 6. Results

(The first read of each arm is logged in batch680's `READS.tsv`. Tools: `~/test/gbcms/harness/plan670/clip13/`
(`m2_reads.py`, `m2_agg.py`, `m2_arms.py`, `m3_check.py`) and `giab/clip13/` (`choose_snv.py`, `fetch.sh`,
`run_m1.py`, `m1_score.py`, `m1_example.py`). A clipped read counts only where its `judge clipsub` line says it
is admitted: its `read call` line carries a call either way. The first HG002 scoring missed this and was redone;
the patient figures were recounted the same way and did not change.)

### M1. HG002: isolated SNV rows with truth for every read

**Rows.** 11,000 rows with depth (het 3,996, hom 2,989, ref 3,997), 1.49 million reads in the slices; 15 arms,
all traced. Control: `admit` on `src_dev44b0` equals `src_s3cmt` on all 11,000 rows. A clipped read counts only
where the judge's `judge clipsub` line says `admitted=true`: its `read call` line carries the call even where the
clip is not admitted (the `off` arm's lines call 359 clipped reads REF or ALT that its counts leave out).

Clip admission is rare in a 35x bwa-mem genome: at `--min-baseq` 20 the judge credits 356 reads by a clip, 0.09%
of its credited reads, and the counts of 140 het and 166 hom rows change.

| `--min-baseq` 20 | admitted clip reads: right / wrong | aligned reads: right / wrong | E |
|---|---|---|---|
| hom rows (truth ALT) | 186 / 1 (0.53%) | 105,410 / 369 (0.35%) | E1 (bound 1.35%) |
| ref rows (truth REF; the ALT is a random base) | 21 / 1 (4.5%) | 142,940 / 9 (0.01%) | E2 (bound 1.01%; 95.5% right; 22 reads) |
| het rows (truth: the mate's aligned base) | 33 / 0, 114 undecided | 17,190 / 2 | E1 |
| all | 240 / 2 (0.83%) | 265,540 / 380 (0.14%) | E1 (bound 1.14%) |

The two wrong reads: a hom-row read clipped 23 bases with the site's REF base at Q25 (the clip's other bases hold
6 mismatches, 4 below Q20); a ref-row read aligned on 29 bases between a 79-base and a 43-base clip (a chimera),
the site in the tail clip at Q37, the tail's 16 other mismatches all at Q11. The judge's tallies count only
confident bases, so on its alignment the second clip is clean (19 matches, no mismatch): `clean:N` and
`anchored:N` keep it.

**The options at HG002** (clip-admitted reads kept, against `admit`'s 240 right and 2 wrong):

| Arm | right kept | wrong kept | het VAF − 0.5 (mean, points) | mean \|VAF − truth\| het / hom / ref |
|---|---:|---:|---:|---|
| rules | 0 | 0 | −0.42 | 0.0741 / 0.0044 / 0.0001 |
| `admit` | 240 (100%) | 2 | −0.34 | 0.0741 / 0.0044 / 0.0001 |
| `anchored:1` | 212 (88%) | 2 | −0.35 | 0.0740 / 0.0044 / 0.0001 |
| `anchored:3` | 137 (57%) | 2 | −0.37 | 0.0741 / 0.0044 / 0.0001 |
| `anchored:5` | 84 (35%) | 2 | −0.38 | 0.0741 / 0.0044 / 0.0001 |
| `clean:0` | 162 (68%) | 1 | −0.35 | 0.0741 / 0.0044 / 0.0001 |
| `clean:3` | 72 (30%) | 1 | −0.38 | 0.0741 / 0.0044 / 0.0001 |
| `off` | 0 | 0 | −0.39 | 0.0741 / 0.0044 / 0.0001 |

No ref row reaches ALT ≥ 2 in any arm. **V:** no arm moves mean |VAF − truth| by 0.5 points (they agree within
0.01 points); admission moves the het rows' mean VAF 0.05 points toward 0.5 against `off`. **O:** no option passes
on M1: the `anchored` options remove neither wrong read; `clean:0` removes one of the two but keeps 68% of the
right reads.

**End distance (het rows).** Aligned reads carry 1.2 points less ALT within 4 bases of the read end than 10 or
more bases in (0.486, n 9,532, against 0.498); the 68 admitted clip reads there are 98.5% ALT, so admission
lifts the 0-4 bin to about 0.490: it takes back about 30% of the end's reference bias, the bias Cornish et
al. describe (§7).

**Sweep** (`--min-baseq` 10 and 30; HG002's qualities are binned 2, 11, 25, 37):
- At 30: admitted clips 198 right, 1 wrong (0.5%), aligned 0.14%: E1. Het VAF − 0.5: rules −0.43, `off` −0.42,
  `admit` −0.37 points.
- At 10: admitted clips 210 right, 7 wrong (3.2%), aligned 0.21%: E2 (96.8% right). Five of the seven are at
  ref rows (6 right, 5 wrong; 11 reads, below the floor, so reported, not read): reads whose clip holds the site's
  base at Q11 or a long clip full of Q11 mismatches, which the judge's tallies now count as confident. Het VAF −
  0.5: rules −0.41, `off` −0.38, `admit` −0.33 points; ref rows with ALT ≥ 2: 7 in every arm, the rules'
  included.

**What HG002 cannot show:** ABRA2's clips, cfDNA consensus reads, a tumour's low-VAF rows, and clip classes large
enough to compare (2 wrong reads in all at Q20).

### M2. Patient rows: the reads the judge admits by a clip

**Rows.** One run per BAM (308: IMPACT tumour 280, IMPACT normal 10, ACCESS duplex 9, ACCESS simplex 9), 9,470
tier plain SNV rows, 3,544 of them differing (judge against rules, 44b02197). Every read with a `read call` line at
a row is placed by its own record; its base at the site is confident at Q20 (the runs' `--min-baseq`).

**Per-read checks, all plain SNV rows** (the admitted reads all sit at differing rows but one):

| | IMPACT tumour | ACCESS simplex | ACCESS duplex | IMPACT normal |
|---|---|---|---|---|
| aligned over the site: REF / ALT / third | 3,666.4k / 1,295.7k / 2,698 | 195.6k / 17,256 / 12 | 269.8k / 26,835 / 0 | 17,818 / 210 / 20 |
| third bases among confident aligned | 0.054% | 0.006% | 0% | 0.11% |
| site in a soft clip: REF / ALT / third | 785 / 5,049 / 1,559 | 16 / 26 / 3 | 1 / 1 / 2 | 5 / 6 / 2 |
| admitted by the judge: REF / ALT / third | 248 / 3,755 / 130 | 16 / 24 / 1 | 0 / 0 / 1 | none |
| third bases among confident admitted | 3.1% | 2.4% | (1 read) | |
| third bases among clipped, not admitted | 44% (1,429 of 3,260) | 2 of 4 | | |
| admitted, mate aligned over the site: ALT agree / disagree | 2,741 / 2 | 7 / 1 | | |
| same, REF agree / disagree | 92 / 0 | 6 / 0 | | |
| pairs both aligned over the site: disagree | 130 of 1,135.7k (0.011%) | 23 of 34.4k (0.07%) | 16 of 51.5k | 1 of 5.8k |

The judge's own calls already turn away most noisy clips: a third base is 21% of all clipped confident bases at
these rows, 44% of the clipped reads the judge does not admit, and 3.1% of those it admits; of the 130 admitted
third-base reads it calls 119 another allele. Of the 3,932 admitted reads it credits (IMPACT tumour), 17 (0.43%)
carry a confident base that is not the called allele's in their own record (placed contiguously).

**Bars (E), IMPACT tumour** (the one stratum with many admitted reads):
- Mate check: 2 of 2,835 admitted REF or ALT reads disagree with an aligned mate (0.07%) against 0.011% for
  aligned pairs; E1's bound is 1.01%: **E1**.
- Third-base control: admitted, 130 third bases of 4,133 confident, so about 65 wrong ALT (1.7% of the 3,755
  admitted ALT reads); aligned, 0.054%, so about 0.03%. E1's bound is 1.03%: above it, right about 98%: **E2**.
- Classes an option can name (third-base control within the clips the option removes): `clean:0` removes ALT 988,
  REF 162, third 128 (10% third; about 6.5% wrong ALT, so about 93% right); `anchored:1` removes ALT 910, REF 58,
  third 123 (11%; about 93% right). Clips with no aligned mate over the site (no option names them): ALT 1,012,
  REF 156, third 111 (8.7%; about 95% right). No class falls below 90% right: **no E3**.
- ACCESS simplex: 41 admitted, 1 of 14 mate-checked disagrees (7%; 13 of 14 right), 1 third base: **E2**, on 14
  reads. ACCESS duplex (1 admitted read) and IMPACT normal (none at 31 rows): reported, not read.

So the stricter measure puts the IMPACT tumour clips at E2: real, with about 1 to 2% more wrong ALT than aligned
reads, and the wrong ones sit in the clips with no mate over the site and with more confident mismatches in the
clip. The mate check (one library molecule) cannot see damage made before amplification; the end-distance check
below covers that.

**What the clipped ALT reads are.** BWA-MEM never clips one mismatch (§3, §7), so a clipped ALT read holds a
second difference near its end. Placed contiguously against the reference, 65% of the admitted ALT clips (2,447
of 3,755) hold exactly one other confident mismatch, 8% two, 12% three or more, 14% none (low-quality
mismatches, an indel, or ABRA2's clip). On the judge's alignment to the called haplotype, which carries the
changes the row's other reads show, 74% are clean (`clean:0` keeps 2,767): the second difference is mostly a
change the other reads carry too, not an error. 201 hold an adapter start further into the clip (the site still
inside the fragment); 2 have an SA tag. They are spread thin: 2,315 of the 9,059 IMPACT tumour rows hold one
or more (1,628 exactly one, 620 two to four, 67 five or more, 5 twenty or more).

**Clip classes** (IMPACT tumour, admitted reads by their base at the site; the third-base control per class;
wrong ALT estimated as third bases / 2):

| Class | ALT | REF | third | third share | wrong ALT (est.) | ALT calls right |
|---|---:|---:|---:|---:|---:|---:|
| clip of 1 to 5 bases | 2,935 | 44 | 27 | 0.9% | about 14 | 99.5% |
| clip of 6 or more bases | 820 | 204 | 103 | 9.1% | about 52 | 93.7% |
| 0 to 2 other confident mismatches in the clip | 3,289 | 158 | 43 | 1.2% | about 22 | 99.3% |
| 3 or more | 466 | 90 | 87 | 13.5% | about 44 | 90.7% |
| 0 to 2 other mismatches at any quality | 3,164 | 41 | 32 | 1.0% | about 16 | 99.5% |
| 3 to 5 | 171 | 77 | 27 | 9.8% | about 14 | 92.1% |
| 6 or more | 420 | 130 | 71 | 11.4% | about 36 | 91.5% |
| more bases clipped than aligned (a chimera's shape) | 193 | 31 | 6 | 2.6% | about 3 | 98.4% |
| no aligned mate over the site | 1,012 | 156 | 111 | 8.7% | about 55 | 94.5% |

The short clips, 78% of the admitted ALT reads, are as clean as the mate check says. The errors sit in long
clips with many mismatches (a read end whose quality collapsed, or another molecule's sequence): those classes
are at about 91 to 92% right by the estimate, above the E3 line of 90%, and no switch names them as they stand
(`clean:N` counts only confident mismatches, on the judge's own alignment). A chimera's shape is not noisier.

A rule the classes suggest, measured here by class only (no switch builds it): admit a clip only where its other
bases hold at most 2 mismatches at any quality. On the patient rows it keeps 84% of the admitted ALT reads and
removes about 50 of the about 65 wrong ones, so it passes O on the third-base estimate. On HG002 it removes both
wrong reads but keeps 45% of the right ones (108 of 240): the binned qualities of that run put Q11 mismatches in
most long clips, right or wrong. It fails O there.

**End-distance symmetry** (IMPACT tumour, all plain SNV rows; the ALT share of counted reads by the site's
distance from the read end, clip included; `off` = the judge's aligned reads alone;
the rules path's counted reads match `off` within 0.01 points over all IMPACT tumour rows: 26.14%, 25.95%,
26.11%):

| Rows | Count | 0-4 | 5-9 | 10+ |
|---|---|---:|---:|---:|
| C>T or G>A (71% of reads) | judge `off` | 27.26% | 26.97% | 27.07% |
| | judge `admit` | 27.70% | 27.00% | 27.08% |
| other substitutions | judge `off` | 23.41% | 23.48% | 23.73% |
| | judge `admit` | 23.85% | 23.52% | 23.74% |

Admission adds 0.44 points to the 0-4 bin in both kinds. Where deamination cannot make the ALT (other
substitutions), `off` is depleted at the ends (−0.32 points against 10+; about 3 standard errors) and `admit`
is flat (+0.11, about 1): admission restores what the clip took. At C>T and G>A rows the aligned reads already
carry 0.19 points more ALT at the ends (an end artefact the rules count too) and admission adds its 0.44 on top.
The admitted clips are not enriched for C>T rows (73% of the added reads against 71% of all reads).

**The option arms** (batch680, develop 44b02197, the same 308 runs; summed over the 9,470 plain SNV rows; read
counts AD, RD and fragment counts ADF against `admit`; rows whose VAF = AD/(RD+AD) moves by 0.01 or more):

| Arm | rows equal to rules | AD | ADF | RD | VAF moves ≥ 0.01 | ≥ 0.05 |
|---|---:|---:|---:|---:|---:|---:|
| rules | 9,470 | −3,578 | −888 | +1,163 | 41 | 1 |
| judge `admit` (RJ-13) | 5,926 | 0 | 0 | 0 | 0 | 0 |
| `anchored:1` | 6,309 | −840 | −167 | −53 | 1 | 0 |
| `anchored:3` | 7,150 | −2,555 | −580 | −107 | 16 | 0 |
| `anchored:5` | 7,720 | −3,425 | −796 | −132 | 23 | 0 |
| `clean:0` | 6,207 | −915 | −640 | −156 | 22 | 0 |
| `clean:3` | 7,351 | −2,976 | −867 | −216 | 26 | 0 |
| `off` | 8,065 | −3,716 | −972 | −260 | 31 | 0 |

IMPACT tumour holds all of it but ACCESS simplex (`off`: AD −24, ADF −15; `clean:0`: 0 and 0); ACCESS duplex
and IMPACT normal do not move under any option. (The rules' RD +1,163 is M3's margin, not a clip.)

Admission adds 3,716 ALT reads but only 972 ALT fragments: 2,743 of the admitted ALT reads have a mate already
holding the site aligned, so they add a read to a molecule already counted. The molecules admission adds come
from the clips with no mate over the site, the class with the most third bases (8.7%; about 55 wrong ALT of
1,012). The options split the two classes differently: `anchored:1` removes mostly reads whose molecule stays
counted (AD −840, ADF −167); `clean:0` removes mostly added molecules (ADF −640 of the 972, 66%), keeping 30% of
the no-mate ALT clips (307 of 1,012; one of their 111 third bases) and 90% of the mate-checked ones.

**The same switch at the tier's other substitution rows** (it acts at every row that keeps its length; same runs,
against `admit`):

| Arm | MNV rows (742; AD 93,449) | VAF moves ≥ 0.01 / ≥ 0.05 | SNV beside another row (1,487) | VAF moves ≥ 0.01 / ≥ 0.05 |
|---|---|---|---|---|
| rules | AD −5,010, ADF −3,552 | 262 / 5 | AD −1,277, ADF −664 | 57 / 3 |
| `anchored:1` | AD −1,762, ADF −1,235 | 19 / 0 | AD −222, ADF −116 | 0 / 0 |
| `anchored:3` | AD −5,250, ADF −3,732 | 269 / 0 | AD −686, ADF −362 | 9 / 0 |
| `anchored:5` | AD −6,908, ADF −4,916 | 366 / 1 | AD −1,064, ADF −564 | 24 / 0 |
| `clean:0` | AD −169, ADF −129 | 2 / 0 | AD −470, ADF −302 | 20 / 0 |
| `clean:3` | AD −5,384, ADF −3,840 | 275 / 0 | AD −975, ADF −541 | 30 / 0 |
| `off` | AD −7,750, ADF −5,421 | 416 / 7 | AD −1,473, ADF −799 | 51 / 0 |

An MNV's carriers are clipped far more often (two or more changed bases at a read end make BWA-MEM clip), so the
clip decides 8.3% of MNV ALT reads and the VAF of 56% of MNV rows; `clean:0` keeps nearly all of them (the MNV's
other changed bases are on the called haplotype). This is the class #304 decided on (HG002 het MNV VAF 0.435
admitted against 0.391 without, §2).

**Bar O on M2** (right = mate-concordant reads, the bar as fixed): `clean:0` keeps 88% of them (2,499 of 2,833)
and removes 1 of the 2 mate-discordant ALT reads: it passes as written. Every other option keeps less than 80%
(`anchored:1` 76%, `anchored:3` 29%, `clean:3` 23%, `anchored:5` 5%): they fail. But the bar's right set is the
mate class, where `clean:0` acts least; where it acts (the molecules admission adds), it removes about 55 wrong
ALT with about 650 right ones (third-base control), about 12 right reads per wrong one. M1's hom and ref strata
give truth to every read, mate or not, and decide this.

### M3. The REF-to-neither reads: the judge's margin

At the 3,544 differing tier plain SNV rows (308 runs, one per BAM; develop 44b02197's traced logs), 1,400 reads
are REF on the rules path and neither REF nor ALT under the judge (IMPACT tumour 1,364, IMPACT normal 14, ACCESS
simplex 19, ACCESS duplex 3); 175 runs hold at least one. Every one is aligned over the site in its own record
with a confident REF base there (none is clipped, none a duplicate, none below MAPQ 20).

The rule that moves them is the judge's margin (`decide()` in `rust/src/counting/judge/decide.rs`; RJ-16,
RJ-26): a read counts for the class whose best whole-read score beats both other classes' best by `DELTA` (4),
else it is depth only (or another allele where X ties one allele and beats the other). Each read's scores
(alt, ref, other), from its `haplotype judge` line, place it:

| Path | Reads | Share | Runs |
|---|---:|---:|---:|
| margin: REF short of ALT or the other states by 1 to 8 | 1,025 | 73.2% | |
| margin: all three classes score the same | 311 | 22.2% | 72 |
| REF wins the margin; RJ-7's fit check then makes it another allele (the best haplotype leaves an indel at X's site) | 64 | 4.6% | 30 |
| **margin, all** | **1,336** | **95.4%** | **172** |

Bar: one code path explains 95.4% of the moved reads, in 172 runs, so the rule is named: **the margin**. The
judge calls 986 of them depth only and 414 another allele (411 with the fit check's trace line); either way the
read counts for neither REF nor ALT.
Most fit REF poorly over the whole read: REF's best is below −8 (two confident mismatches or more, or an indel
and more) for 937 of the 1,400, so another alignment of the same read, to ALT or to a state other reads show
(a found allele), comes within 4 of REF's. 229 hold an indel of their own within 5 bp of the site; 573 have a
mate holding REF there (aligned, confident), 727 have no mate read over the site.

So the judge does not take REF from these reads by their base at the site: their whole read does not tell REF
from another state by the margin, and the judge counts only what the bases tell (RJ-33: bases decide; a read
that tells no allele is depth). The rules path reads the base at the CIGAR's column and counts REF. This is the
decided margin working as designed, not a clip effect and not an RJ-13 question; the `GBCMS_JUDGE_NEITHER` and
`GBCMS_JUDGE_REFBASE` switches cannot reach it (they act on substitutions of two or more bases and on delins).

**Current code.** The judge of develop 6d280102 (`src_s3cmt`, arm `clip13_m3_s3cmt`, traced) on the 3 runs
holding the most moved reads (250 of the 1,400): all 250 stay neither, each with the same call and the same
three scores as on 44b02197; the judge's count fields are equal on all 960 plain SNV rows of the 3 runs.

## 7. Survey: soft-clipped bases at an SNV in other tools

Public sources, read 2026-12-13 (code or manual at the named file; the GATK and BWA-MEM lines were read a
second time on their own). "Not documented" means no statement or code path was found.

| Tool | Counts a clipped base at an SNV? | Guard |
|---|---|---|
| GetBaseCountsMultiSample (the C++ original) | No: the CIGAR walk finds the site only in an `M` block. | none |
| samtools / bcftools mpileup, bam-readcount, freebayes, LoFreq, GATK ASEReadCounter | No: pileups over aligned bases. | no option to count them |
| Pisces | No for SNVs (its MNV phasing can use a clip; SNVs excluded). | |
| VarDict | Only toward REF: clipped bases matching the reference (quality > 10) are un-clipped up to the first mismatch. | clips of 20+ bp with an SA tag are chimeric |
| GATK HaplotypeCaller, Mutect2 | Yes: clips are reverted to aligned bases before assembly and the PairHMM (`AssemblyBasedCallerUtils.finalizeRegion`). | only for a read with a well-defined fragment size (paired, mates mapped, facing); else hard-clipped; `--dont-use-soft-clipped-bases` (the RNA workflow sets it); bases past the mate's start removed |
| Octopus | Yes, whole read against haplotypes. | masks: all clips, below a quality, N boundary bases, inverted-copy clips (defaults not confirmed) |
| Strelka2 | Only where realignment over a candidate indel un-clips the read and scores better. | |
| DeepVariant | Not as bases: clips choose realignment windows; the realigner aligns the whole read to haplotypes, so a clip can become aligned bases. | |
| Platypus | No by default (`--trimSoftClipped 1` sets their quality to 0). | |
| ABRA2 (upstream of IMPACT and ACCESS) | Can turn a clip into aligned bases (whole read mapped to assembled contigs). | else the original clips are kept |
| Clair3, fgbio pileup | Not documented. | |

**Pattern.** Counters that read the CIGAR never count clipped bases; haplotype callers do, each behind a
guard, and the guards have one aim: keep bases that belong to the fragment. GATK's guard is ours (RJ-10: a
paired read facing its mate, bases inside the fragment); RNA is out in both (RJ-18 and the GATK RNA workflow).
No tool keeps a clip only when its other bases are clean (`clean:N`) or long (`anchored:N`); Octopus's
boundary mask is the nearest.

**Clip arithmetic** (`bwamem.c`, `mem_chain2aln`: an end is clipped when the to-end score is at most the best
local score minus `pen_clip5`/`pen_clip3`, 5 by default; match 1, mismatch 4): a single mismatch at or near
the end is never clipped; a clip needs two or more mismatches in the tail (at most 3 matches among them) or an
indel within about 2 bases of the end. STAR (+1/−1, local ends) clips a lone mismatch at the last or
second-last base, so a 1-2 base STAR clip can be the ALT base alone (the RNA finding of D1). ABRA2 has no clip
rule of its own.

**Literature.** Cornish et al. 2020 (doi:10.1093/bioinformatics/btaa514; preprint doi:10.1101/836171): the
Isaac aligner clips read ends that carry a non-reference base, het SNP fractions fall below 0.5, and a
counter of aligned bases inherits the loss within 5 bases of read ends. Haile et al. 2019
(doi:10.1093/nar/gky1142): FFPE libraries hold chimeric artefact reads that show as clipped tails and false
variants. Schirmer et al. 2016 (doi:10.1186/s12859-016-0976-y): errors rise toward the 3' end. No paper was
found that measures the error rate inside clipped tails.

The full table with links and the unverified items: the session notes' `rj13-survey.md` (not in the repo).

## 8. Options for the operator

### The reading, by the bars of §4

- **E.** M1 (HG002): E1 over all strata (0.83% wrong against a bound of 1.14%); the ref stratum is E2 on 22 reads
  (1 wrong, a chimera). M2 (IMPACT tumour): E1 by the mate check, E2 by the third-base estimate (about 98% right);
  ACCESS simplex E2 on 14 mate-checked reads; ACCESS duplex and IMPACT normal hold nothing to read. No class
  falls below 90% right on either truth (E3 nowhere). At `--min-baseq` 10, HG002 is E2 (96.8% right).
- **O.** No option passes on both truth sets: `clean:0` passes on M2's mate-concordant reads and keeps 68% of
  HG002's right clip reads; the `anchored` options remove neither HG002 wrong read; the any-quality rule (§6 M2)
  passes on M2's estimate and keeps 45% at HG002.
- **V.** No option moves mean |VAF − truth| by 0.5 points; admission moves HG002's het VAF 0.05 points toward
  0.5.
- So the fixed reading is "E2, and no option passes O": K and X come to the operator with the exchange, after the
  search of the protocol's §6. That search (clip length, confident and any-quality mismatches in the clip, a
  chimera's shape, the mate's state, `anchored:N`, `clean:N`) found no rule better on every axis.
- **M3** is named: the judge's margin (95.4% of the moved reads, 172 runs). It is not a clip question and no
  option here touches it.

### The options

| | **K**: keep RJ-13 (`admit`, today) | **N**: narrow to `clean:0` | **X**: no clip at substitution rows (`off`) |
|---|---|---|---|
| The rule | a clip inside the fragment counts as the read's bases | as K, only where the clip's other bases hold no confident mismatch against the called haplotype | a read whose site lies in its clip is depth only at SNV and MNV rows; indel rows keep RJ-13 |
| Patient plain SNV rows (9,470), against K | none | AD −915, ADF −640, RD −156; VAF moves ≥ 0.01 at 22 rows | AD −3,716, ADF −972, RD −260; 31 rows |
| Patient MNV rows (742) | none | AD −169; 2 rows | AD −7,750 (8.3%); 416 rows, 7 by 0.05 or more |
| Wrong / right ALT reads removed (plain SNV, third-base estimate) | none | about 64 / 924 (1 to 14) | about 65 / 3,650 (1 to 56) |
| HG002 clip reads removed: wrong / right | none | 1 / 78 | 2 / 240 |
| HG002 het VAF − 0.5 (mean) | −0.34 points | −0.35 | −0.39 |
| Read-end reference bias | patient non-C>T rows flat; 30% of HG002's taken back | not measured | back (patient −0.32 points; HG002 −1.2) |
| Data types moved | none | IMPACT tumour (ACCESS simplex RD −1) | IMPACT tumour, ACCESS simplex (AD −24) |
| Other tools | GATK HaplotypeCaller and Mutect2 (clips reverted on a well-defined fragment), Octopus | none found | the pileup counters and the C++ original |
| Contract tests | all kept | all kept | `test_a_clip_admits_a_read_only_inside_its_fragment` fails (an expectation change: the operator's word first) |
| What stays wrong | about 1.7% wrong ALT among admitted clips at IMPACT tumour (about 65 reads over 280 runs), most in long clips with many mismatches; more at `--min-baseq` 10 | the chimera HG002 shows (its junk is all low quality); 14 right reads lost per wrong one | the end bias, and a rule split by row type against #304 |

`anchored:1`, `:3`, `:5` and `clean:3` are measured too (§6) and none passes O: the `anchored` options remove no
wrong HG002 read and keep fewer mate-checked reads than N; `clean:3` keeps 30% or less of the right reads. The
measurements favour **K**: X removes 56 right reads per wrong one at plain SNVs and takes 8% of the ALT reads at
MNV rows, where #304's truth decided for admission; N fails O at HG002 and removes 14 right reads per wrong one.
K's residual is named above.

**What would settle the residual:** clipped reads at hom-REF truth in ABRA2-realigned data. The tumour's somatic
rows genotyped on its matched normal give that (a somatic site is REF in the normal, CH and germline aside): admit
against `off`, the settling test the 2026-11-10 reviewer named and still not run. The noisy class (long clips with
many mismatches) needs that truth before any rule names it; it holds about 16% of the admitted ALT reads (3 or
more other mismatches at any quality).

### Worked example (HG002, public; one row, every option)

chr17:20,607,738 T>C, HG002 hom ALT (truth VAF 1.0). Reference `TTCCTTC[T]CTCCCTC`. The reads whose clip holds the
site (aligned bases upper case, clip lower case, the site in brackets):

```
                        aligned end  site  clip     the judge's tally past the site    mate
read 1  148M3S          ...TTCCTTC   [C]   tt       1 match, 1 mismatch                 aligned, C at Q37
read 2  146M5S          ...TTCCTTC   [C]   ttcc     2 matches, 2 bases below Q20        none over the site
read 3  146M5S          ...TTCCTTC   [C]   ttcc     3 matches, 1 mismatch               none over the site
reads 4-6  131M20S, 116M35S, 101M50S: the clip reads on into a TTCC repeat; the judge calls them another allele
```

Read 1 shows the clip arithmetic of §3: the ALT and one more mismatch in the last three bases, so BWA-MEM clipped
them; its mate holds the ALT aligned. All three are right (hom ALT).

| | rules | `off` (X) | `admit` (K) | `anchored:1` | `anchored:3` | `clean:0` (N) | `clean:3` |
|---|---|---|---|---|---|---|---|
| reads 1-3 counted ALT | none | none | 1, 2, 3 | 1, 2, 3 | 3 | 2 | none |
| RD / AD | 1 / 33 | 0 / 29 | 0 / 32 | 0 / 32 | 0 / 30 | 0 / 30 | 0 / 29 |
| VAF | 0.971 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |

(The judge counts 4 of the rules' aligned ALT reads and its REF read as neither here, by its whole-read call, not
by a clip.)

A het row shows the VAF side. At chr6:145,229,263 C>T three reads hold the site in a clip of 53, 69 and 97 bases:
the T at Q25 to Q37, zero to three bases into the clip, then a tail of C and A with 12 to 29 confident
mismatches; one read's mate holds the T aligned. Rules, `off` and `clean:0` give 22 of 45 (0.489); K and
`anchored:1` give 25 of 48 (0.521). At this row admission moves VAF away from 0.5; over all 3,996 het rows the
admitted clips move the mean 0.05 points toward it.

### RNA, the same class

The RNA judge admits no clip (D1, #333, 2026-11-22): STAR clips a lone mismatch at the last or second-last base, and
90% of RNA's false credits came through end clips of 1 to 5 bases. DNA's reads differ there: BWA-MEM never clips
one mismatch (§3), and DNA's clips of 1 to 5 bases are its cleanest class (99.5% right on the patient rows). No
option here reaches RNA rows: none moves. The RNA carrier path's reading of a mid-exon clip at MNV and complex rows
(RJ-18, `test_a_mid_exon_clip_is_allele_evidence`) is outside the switch.

### Contract tests every option must keep

- `tests/test_haplotype_judge_contract.py::test_a_clip_admits_a_read_only_inside_its_fragment`: an SNV's carriers
  with the site in a 13- to 20-base leading clip count when paired inward, not when unpaired. K and N keep it (12
  to 19 matching bases past the site, no mismatch); X fails its paired half.
- `tests/test_read_inputs_contract.py::test_an_adapter_base_on_an_snv_is_not_the_reads` (RJ-10): every option.
- `tests/test_binning_invariance.py::test_haplotype_judge_clip_carriers_do_not_depend_on_bin_geometry` (an indel
  row, outside the switch): every option keeps binning invariance.
- `tests/test_rna_group3_contract.py::test_an_rna_soft_clip_is_not_allele_evidence` (D1): untouched.

A narrowing (N, or a rule on the noisy class) needs a red-first test of the reads it turns away, for SNV and MNV
rows, before any build; no count changes on this page.

### Data types and truth sources

| | Rows | Truth | Admitted clip reads |
|---|---|---|---|
| IMPACT tumour (ABRA2) | 280 runs, 9,059 plain SNV, 740 MNV | mate check, third-base estimate | 4,151 (plain SNV) |
| IMPACT normal | 10 runs, 31 plain SNV | the same | 0 |
| ACCESS duplex | 9 runs, 190 plain SNV | the same | 1 |
| ACCESS simplex | 9 runs, 190 plain SNV | the same | 41 |
| WGS, HG002 (bwa-mem, no realignment) | 11,000 isolated SNV | GIAB v5.0q, per read | 356 |
| WES | no plain SNV row in the set | | not measured |
| RNA | out by D1 | | none admitted |

ACCESS is not split by collapser generation (42 admitted reads in all).

## 9. Decision (2026-12-13)

- **K is decided (2026-12-13).** RJ-13 stays as it is at every row type: a soft clip inside the fragment, on an
  inward pair, holds the read's own bases and is judged by the same rules at SNV, MNV and indel rows.
- **N (`clean:0`) is not taken:** it fails bar O at HG002 (it keeps 68% of the right clip reads) and removes about
  14 right reads per wrong one on the patient rows.
- **X (no clip at substitution rows) is not taken:** it removes about 56 right reads per wrong one at plain SNVs
  and 8% of the ALT reads at MNV rows, brings back the read-end reference bias, and splits one clip rule by row
  type against #304.
- **The residual stays named:** about 1.7% wrong ALT among admitted clips at IMPACT tumour, most in long clips with
  many mismatches. The matched-normal settling test (§8) stays listed as the way to settle it. It is not
  scheduled; on HPC it is a new kind of job that reads clinical BAMs, so it runs only after the operator's yes.
- **The REF-to-neither moves stay as they are:** they are the judge's decided margin (§6 M3), so nothing changes
  there.
