# #335: a hybrid by variant type (the rules path for some rows, the judge for the rest)

Status: decided 2026-12-13: H1 and H2 rejected, H3 measured as G1 and stopped (§9) · a count decision: it follows `.agents/rules/decision-protocol.md` · base develop
6d280102 · parents: `335-phase3.md` §4 (added on 2026-12-13), the floor (`335-floor-pf101.md` §6), memory
`speed-floor` and `universal-haplotype-judge`

## 1. The question

The judge is above 1.5 times the C++ tool in three floor cells, and about 90% of production rows are SNVs.
The time rule (memory `speed-floor`, decided 2026-12-01): a path that gives the same counts must meet the
floor; only where the judge is measurably more accurate may it be slower. So: on which rows is the judge
measurably more accurate than the rules path? Where it is not, could those rows take the rules path, and the
judge keep the rest?

## 2. What is decided today (read before any option)

- **One judge for every row** (decided 2026-10-23, memory `universal-haplotype-judge`): one read-to-haplotype
  judge for every event size; the DNA default in 6.8.0 through #331, after its gate (J1 to J6).
- **RJ-33** (decided 2026-11-11): the allele is judged from the read's bases against every candidate
  sequence; the CIGAR only says where to look and never decides a call or breaks a tie. The rules path meets
  it when the judge is the default. A hybrid that counts some rows by the CIGAR's placement amends RJ-33.
- **RJ-25 (2), #398** (decided 2026-11-03): already a route by type. On the rules path, an SNV row whose site
  meets a listed indel or delins is judged by its bases (the sequence judge). Its speed cost is #412.
- **RNA:** the judge refuses RNA today (#333), so RNA rows take the rules path in every option below.

## 3. Options

| Option | Which rows take the rules path | Counts change? | RJ-33 |
|:--|:--|:--|:--|
| H0 | none: the judge on every row (today's plan) | no | kept |
| H1 | every SNV row, except #398's | yes, where the paths differ | amended |
| H2 | a plain SNV row: an SNV with no other listed row of the run within 150 bp (one read's reach) | yes, where the paths differ | amended |
| H3 | an SNV row only where a check proves the judge would give the same counts (an exact speed-up) | no | kept |

H3 is not a count decision: it is a speed-up of the exact class (`335-phase3.md`), if a cheap check exists.
Its check must cover every reason the judge can differ from the CIGAR at an SNV (an indel or clip near the
site, the fit floor, the margin, the other states, found alleles, the copy check, the AS, XS, NM and YO tags
under RJ-37).

## 4. Measurement 1: where the paths differ (existing runs; the bar fixed before the read)

**Runs:** batch680's arms `g335_s3cmg_rules` and `g335_s3cmg_judge` (S3c's merged gate, 2026-12-11; the code
of develop 6d280102, counts identical by the gate). Sets: `tier` (DNA tumour and normal panels; the judge
arm skips RNA), `across` (ACCESS matched normals, duplex and simplex), `wes`, `hg002` (public). Every job
traced, one thread.

**Row classes** (from the run's own rows; the same run's rows only): plain SNV (H2's rows); SNV beside a
listed row within 150 bp, not #398; #398's SNV (a listed indel or delins whose REF span meets the site);
MNV; insertion; deletion; delins and complex.

**Figures per set and class:** rows compared; rows identical in every count field (REF, ALT, depth, N, the
four strand counts, the fragment counts and their strands); rows that differ, split by the judge's ALT
lower or higher; the median and largest |ALT difference|; rows whose VAF moves by 0.01 or more and by 0.05 or
more.

**Truth figures:**
- HG002 (germline hets, truth VAF 0.5): at plain SNV rows that differ, how many rows each path puts closer to
  0.5.
- ACCESS matched normals (`across`; the rows are mostly somatic sites, so a normal should read REF): the ALT
  reads at plain SNV rows under each path. Fewer is less false ALT, with the caveat that a normal can hold
  germline or CH reads.
- What this cannot see: tumour truth (no sign-out read here: cBioPortal is out of bounds); reads the two
  paths both get wrong. The patient bases-only oracle (`oraclev3`) can judge differing rows read by read; it
  runs only if R-c below applies.

**Speed share:** the share of the floor kit's rows that are plain SNVs (counts only): the most H2 can take
from the judge's time, if time follows rows.

**Reading, fixed before the numbers:**
- R-a: plain SNV rows identical in at least 99.5% of rows in every set, and the differing rows show no truth
  gain for the judge (HG002 and the normals tie or favour the rules path, within the harness' noise floor
  of 0.5 points and 2 reads) → the judge earns no time on plain SNVs. H2 and H3 go to the operator, with
  H2's RJ-33 amendment named.
- R-b: the differing rows favour the judge on truth beyond the noise floor → the judge earns its time on
  plain SNVs. No count hybrid; only H3 is pursued.
- R-c: anything else → the differing rows are read class by class (worked examples, the patient oracle)
  before a recommendation.

The first read of the arms for this page is logged in batch680's `READS.tsv`.

## 5. Result of measurement 1 (2026-12-13; local tools `plan670/hybrid/cmp_hybrid.py`, `m1_fields.py`, `m1_attr.py`)

Row classes use a 150 bp reach. The `#398 SNV` class here is an approximation (an SNV within one base of a
listed indel's or delins's span); the engine's own `meets` is narrower.

| Set (runs) | Class | Rows | Identical | Differ | Judge ALT higher / lower | Median, largest \|ALT change\| | VAF moves ≥ 0.01 / ≥ 0.05 |
|:--|:--|--:|--:|--:|--:|:--|--:|
| tier, DNA panels (378) | plain SNV | 15,088 | 70.55% | 4,444 | 2,514 / 49 | 1, 92 | 54 / 1 |
| tier | SNV beside a row | 4,429 | 73.18% | 1,188 | 613 / 23 | 1, 42 | 85 / 3 |
| tier | MNV | 1,156 | 9.69% | 1,044 | 701 / 9 | 3, 79 | 280 / 7 |
| tier | insertion, deletion, delins | 2,629 | 5.9% | 2,475 | 537 / 163 | 0, 236 | 131 / 32 |
| across, ACCESS normals (155) | plain SNV | 20 | 100% | 0 | 0 / 0 | – | 0 / 0 |
| across | SNV beside a row | 247 | 91.50% | 21 (other fields only) | 0 / 0 | 0 | 0 / 0 |
| wes (328) | indels only | 343 | 4.4% | 328 | 157 / 6 | – | 58 / 5 |
| hg002 (7) | no plain SNV rows | – | – | – | – | – | – |

**What changes at the tier plain SNV rows** (judge minus rules, rows): depth higher in 2,815, never lower; ALT
higher in 2,514; REF lower in 1,078 and higher in 170; neither higher in 946. The most common single change is
neither alone (790 rows), then ALT and depth on one strand only (807 rows).

**Attribution** (batch680's develop-44b02197 switch arms, tier plain SNV rows; the judge arm there gives the
same figures as `g335_s3cmg_judge`):

| Arm | Identical | Depth higher | ALT higher | REF lower | Neither higher |
|:--|--:|--:|--:|--:|--:|
| judge | 70.55% | 2,815 | 2,514 | 1,078 | 946 |
| judge, clipped reads off at substitution rows (`GBCMS_JUDGE_CLIPSUB=off`) | 86.18% | 0 | 41 | 1,102 | 946 |
| judge, fit floor off | 70.56% | 2,815 | 2,514 | 1,075 | 946 |
| judge, found alleles off | 70.55% | 2,815 | 2,514 | 1,078 | 946 |
| judge, background off | 70.59% | 2,815 | 2,514 | 1,071 | 946 |

1. **Clipped reads (RJ-13, decided 2026-10-02):** every added read, and nearly all added ALT reads, are reads
   whose soft clip holds the site. The judge counts their bases (RJ-13); the rules path admits none. So at
   these rows the rules path does not meet a decided rule.
2. **REF to neither (about 1,100 rows):** no measured switch moves it. The cause is not yet traced (candidates:
   the aligner's doubt, RJ-33; the neither rule, `GBCMS_JUDGE_NEITHER`; the REF base rule).
3. **Truth:** no truth set holds a differing plain SNV row. HG002's sets hold none; the 20 in the ACCESS
   normals are identical. So which side is right at the 4,444 rows is not measured.
4. **Reading:** R-c. Plain SNV rows are 70.55% identical (below 99.5%), and the truth is not measured.
5. **Row share:** plain SNVs are 65% of the tier rows, and every SNV class together is 84%. The judge's time
   per plain SNV row is lower than per indel row, so H2 would save less than 65% of the judge's extra time.

## 6. How other tools choose where to do haplotype work (survey, 2026-12-13; sources in the links)

No tool found routes by variant type. Each routes by evidence in the reads, by the density of candidates, or
by the confidence of a call.

| Tool | Where it does haplotype work |
|:--|:--|
| GATK HaplotypeCaller, Mutect2 | Active regions from a pileup activity score (soft clips count). Given alleles are always active: `isActive()` returns 1.0 at a force-called site ([HaplotypeCallerEngine.java](https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerEngine.java), [Mutect2Engine.java](https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/mutect/Mutect2Engine.java)). |
| Strelka2 | Active regions where 2 or more candidates lie within 13 bp; a position-wise model elsewhere ([ActiveRegionDetector.hh](https://github.com/Illumina/strelka/blob/v2.9.x/src/c++/lib/starling_common/ActiveRegionDetector.hh); Kim 2018, doi:10.1038/s41592-018-0051-x). |
| DeepVariant | Windows where reads carry mismatches, indels or soft clips are reassembled and realigned ([window_selector.py](https://github.com/google/deepvariant/blob/r1.6/deepvariant/realigner/window_selector.py)). |
| bcftools 1.13+ | BAQ only on reads that overlap reads with an indel; 1.5 to 2 times faster ([PR #1474](https://github.com/samtools/bcftools/pull/1474)). |
| VarDict | Realignment triggered by an indel or a soft clip in a read; SNVs by pileup (Lai 2016, doi:10.1093/nar/gkw227). |
| Clair3 | Pileup for all; the least confident calls go to the full-alignment model (Zheng 2022, doi:10.1038/s43588-022-00387-x). |
| GraphTyper2, Paragraph | Every read near a variant is realigned to the graph (no skip). |
| bam-readcount, the C++ GBCMS | Pileup only. |

Evidence on SNVs: haplotype callers gain mostly at indels (Poplin 2018, doi:10.1038/nbt.4235). Pileup SNV
errors gather in low-complexity sequence and paralogs (Li 2014, doi:10.1093/bioinformatics/btu356); a local
judge cannot fix paralogs. No paper found measures VAF bias at isolated SNVs, pileup against haplotype, and no
tool reports proof that a skip costs nothing.

## 7. What this means for the options

1. **H1 and H2 change counts and drop a decided rule.** At 18.7% of plain SNV rows (2,815 of 15,088) they
   would count fewer reads in depth (RJ-13's clipped reads), and fewer ALT reads at 16.7% (2,514); some
   count differs at 29.5% (4,444). They would also move REF and neither, and they amend RJ-33. The change
   per row is small (VAF moves by 0.01 or more in 0.36% of rows), but the protocol needs truth, and none is
   measured.
2. **A route by row type sees only listed rows.** Pileup fails at an SNV for reasons the rows do not list: a
   clip, an unlisted indel, a second mismatch nearby. Other tools route by these signs in the reads.
3. **H3 has a concrete exact form: per read and state, not per row (G1).** The judge's scorer
   (`rust/src/counting/judge/score.rs`) is semi-global: match 0, a confident mismatch −4, a gap −(6 + k), so
   any alignment with a gap scores −7 or less. Along the read's own gapless diagonal:
   - a score of 0 is the best any alignment can score, so it is the optimum;
   - a score of −4 (one confident mismatch) beats every gapped alignment; it is the optimum unless the read
     fits exactly at another offset on the haplotype (the copy check's case), or another listed row's
     length-changing allele lies in the read's reach: in the state's graph that allele is a branch, not a
     gap, so the read can change diagonal at no cost and score 0 (measured later: `335-phase3.md` §3, 1,334
     states in `c246`; `335-g1.md` §2).

   For a read with no clip and no indel near the site, each state's score at an SNV row is then known
   without the fill. The fill, the sources, the edge walk and the traceback are about 66% of the judge's
   cycles (pf103). Counts stay the same by proof, and the gate checks it. Before any build, check against
   `graph.rs`: the band and the edge flag on a diagonal path, the traceback's choice among equal paths,
   graph haplotypes (in-cis rows), masked bases, and overhangs.
4. **G1 is a phase-3 option, not a count decision.** It falls under P1 to P3 (decided 2026-12-13). First
   measure its reach: the share of read and state pairs whose own diagonal scores 0 or −4.

## 8. Not done yet (before the decision of §9)

- The REF-to-neither cause at about 1,100 plain SNV rows (a trace).
- Truth for the differing plain SNV rows (an HG002 SNV set, or the patient bases-only oracle), needed only if
  H1 or H2 stays open.
- For H2: the effects map, every data type, a worked example and the timing (decision protocol).

## 9. Decision (2026-12-13)

1. **H1 and H2 are rejected (decided 2026-12-13).** No row goes to the rules path by its type: the judge
   stays the one path for every row (decided 2026-10-23). Reasons:
   - every truth outcome ends without a route by type. If the clipped reads are real ALT evidence, H1 and
     H2 drop good reads. If they are not, RJ-13 is wrong for every row type, and the fix is in the judge's
     clip rule, not a route. A tie on HG002 (bwa-mem, no realignment) would not carry to the ABRA2-realigned
     panels, where the rules path's counts follow the aligner's clips;
   - H1 and H2 would reverse three decided rules (one judge, RJ-13, RJ-33);
   - no surveyed tool routes by row type (§6).
2. **H3 was measured as G1 and stopped** (`335-g1.md` §9): exact, but slower than the fill on the panels.
3. **The question the hybrid raised is measured as its own task:** are the clipped reads at plain SNV rows
   real evidence (RJ-13), and which rule moves REF to neither at about 1,100 rows. Plan page
   `rj13-clip-check.md` (a separate branch). A change that it finds goes to the judge for every row type.
   Result: the clipped reads are real evidence (HG002 240 of 242 right, patients about 98%), so RJ-13 is
   kept as it is (option K, decided 2026-12-13). REF to neither is the judge's margin of 4, not the clips.
