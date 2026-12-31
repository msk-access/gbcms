# Which reads off the variant position count in the depth (#405)

Status: decided 2026-12-31: option A for the sequence judge (RJ-38 in the register; section 6).

## 1. The question

A read whose alignment covers the variant position counts in the depth (DP), whatever it shows. Some reads do not
cover it, but their bases still show an allele: the aligner clipped the read across the change, or the read starts
just past the position and is read from the right flank. Where such a read shows REF or ALT, both read paths count it.
Where it shows another allele, the paths differ:

| | Rules path (default) | Sequence judge |
|:--|:--|:--|
| REF or ALT | in DP | in DP |
| Another allele | **not in DP** | **in DP**, `partial_alt` |
| Cannot tell | not in DP | not in DP |

Code: the gate is `engine.rs`, "ANCHOR OVERLAP CHECK". It reads two flags of the read's call. The rules path sets
them for REF and ALT only (`carrier.rs`, `junction.rs`), the judge for every call but depth only (`judge/decide.rs`).

## 2. The options, one rule for both paths and for DNA and RNA

- **A, every allele:** a read off the position that shows an allele counts, whichever allele it shows. The judge does
  this; the rules path would change.
- **B, REF and ALT only:** the rules path does this; the judge would change.

Not an option: to leave out every read off the position. REF and ALT reads there count by decided rules (RJ-13, clipped
bases; RJ-23, equal windows from both flanks), and DP must hold them.

## 3. What each option moves

| Output | Moves? |
|:--|:--|
| `total_count` with its strands, `total_count_fragment`, VCF `DP` | yes |
| `partial_alt`, `any_alt` | yes: a read outside DP is in no column |
| Shares of the depth in the flags (`UNEXPLAINED_READS(n/m)`, the N share) | yes, with `m` |
| `ref_count`, `alt_count`, their fragments, `vaf` = ALT / (REF + ALT) | no, to be checked on every row |
| `gbcms merge` totals | no: they are REF + ALT |
| mFSD | yes, its non-REF class only (20 rows of the 18 mFSD runs on the judge); REF and ALT classes do not move. Observations: not compared |

## 4. Measurement and bar (fixed before any number was read)

One build of develop `53f2663f` with a measurement switch (`GBCMS_OFFANCHOR`), four arms: each path under A and
under B. Sets: the local batch (IMPACT, ACCESS duplex and simplex, normals, WES, HG002, FORTE RNA on the rules path).

1. **REF, ALT, their fragments and `vaf` are equal** under A and B in every row, on each path. One row that differs
   fails the measurement, not an option.
2. **Truth.** Where a sample holds two different non-REF alleles, the reads that show an allele split into the row's
   ALT and the other one, half and half. Measure: ALT / (REF + ALT + `partial_alt`), against 1/2; the option nearer
   to it is the better one. Data: HG002 places where the benchmark holds two different ALT alleles (`tr`, `sv`,
   `sub61`), the `c246` rows in trans, and made-up reads with REF, ALT and a third allele in equal numbers (1/3 each).
   (Changed on 2026-12-31 before any number was read: the first text used ALT / DP. DP also holds the reads that
   cannot tell, which lower ALT / DP under both options, so B would look better by leaving reads out.)
3. **Size.** Rows whose DP moves and by how much, per data type; rows that cross a depth of 20 or 100.
4. **Practice.** What other tools count (survey with sources).

What this cannot see: how a filter downstream of gbcms uses DP. A filter on ALT / DP written by a user moves with
the choice.

## 5. Results (2026-12-31, this Mac; scripts and counts in the harness, `r3/check331/`)

Build: `src_d405` (develop `53f2663f` plus the switch, never merged). 868 judge runs and 905 rules runs per option,
none failed.

**Bar 1 holds.** REF, ALT, their strands and fragments and `vaf` are equal in every row, on both paths, in the MAF and
the VCF runs. Only the outputs of section 3 move.

**Who the reads are** (judge, the reads that count although their alignment misses the position):

| Data | REF | ALT | Another allele | Rows whose DP moves | Reads of all DP | Rows that cross a depth of 20 |
|:--|--:|--:|--:|--:|--:|--:|
| IMPACT | 886 | 15,104 | 986 | 482 of 19,513 | 0.010% | 0 |
| ACCESS | 117 | 96 | 80 | 26 of 3,611 | 0.005% | 0 |
| WES | 52 | 5,798 | 202 | 14 of 354 | 0.312% | 0 |
| HG002 WGS, 35x | 581 | 7,554 | 931 | 370 of 5,026 | 0.590% | 18 |

No row crosses a depth of 100. RNA: 94 rows on the rules path, none moves; too few to judge RNA by.

**Truth, the measure fixed before the run** (HG002, rows with two different ALT alleles, judge; ALT's share of the reads
that show an allele, truth 0.5): it does not separate the options.

| Rows | Pooled share, A | Pooled share, B | Mean distance to 0.5 per row, A | B |
|:--|--:|--:|--:|--:|
| 645 indel rows | 0.340 | **0.361** | **0.2581** | 0.2634 |
| 325 SNV rows | 0.312 | **0.321** | **0.3640** | 0.3655 |
| 456 insertion rows of `c246` | 0.423 | **0.430** | 0.1893 | 0.1893 |
| 454 SNV rows of `c246` | 0.384 | **0.394** | 0.2351 | **0.2331** |

Pooled, B is nearer; per row, A is nearer in two groups, B in one. The share is below 0.5 under both, because a read in a
repeat shows "not this ALT" more easily than "this ALT", on the position as off it. Leaving any "other" read out raises it.

**Truth, two direct tests added after those numbers were read:**

1. At the same places (`tr`, `c246`), the reads off the position are 678 ALT and 867 another allele: 44% to 56%, near the
   true half. B counts the 678 and none of the 867.
2. DP over the depth 150 bases to either side: 0.956 at the 2,136 rows with no read off the position; at the 429 rows
   that move, **0.921 under A and 0.848 under B**.

**Made-up reads** (REF, ALT and a third allele, 1/3 each; ALT's share, judge, A / B): deletion of 12 0.331 / 0.344,
deletion of 30 0.332 / 0.344, insertion of 12 0.327 / 0.339, insertion of 24 0.318 / 0.345, SNV beside a deletion allele
0.347 / 0.361, SNV beside another base 0.333 / 0.333. A is nearer in three, B in one (the insertion of 24), two are level.

**The rules path cannot follow A by the switch alone:** it leaves many of these reads undecided. With the switch on, it
adds 437 reads on IMPACT where the judge adds 986, none at the made-up deletions, and nothing to its third-allele count
at the made-up indels.

**Worked example** (public, chr20:34695602, HG002 holds a deletion of one A and an insertion of one A, no plain copy).
14 reads cover the position; 10 are clipped before it, 3 with the deletion and 7 with the insertion.

| Row | A: REF, ALT, other, DP | B: REF, ALT, other, DP |
|:--|:--|:--|
| `CA>C` | 0, 9, 10, **24** | 0, 9, 3, **17** |
| `C>CA` | 0, 10, 9, **24** | 0, 10, 6, **21** |

**Tests.** 3,586 tests ran per option and path. Each option changes one existing test: A
`test_undecided_clipped_reads_stay_out_of_depth` (it expects DP 10 with 20 clipped third-allele reads left out), B
`test_a_delins_odd_base_in_a_soft_clip_is_read_alike` (it expects such a read as partial evidence).

**Practice** (11 tools read at their source or docs). None lets the allele a read shows decide whether it enters the
depth. The pileup tools and the C++ predecessor go by alignment alone, for every allele; GATK, DeepVariant and VarDict
let realigned reads in, by one test for all alleles (GATK: "informative", for each allele of the record). Not found:
vg call, GraphTyper2, fgbio.

**The four larger HG002 sets** (`tr`, `sv`, `sub61`, `c246`: 23,210 rows; `sv` finished after the decision). REF, ALT
and `vaf` are equal in every row there too; DP moves in 1,181 rows.

- **The depth test holds on `sv` and `sub61`**, which it had not used (`side405.py`; rows with 10 reads or more on both
  sides). Rows that differ, median DP over the depth beside them: `sv` 0.859 under A and 0.752 under B (352 rows, A
  nearer to 1 in 241, B in 106); `sub61` 0.843 and 0.727 (196 rows, 142 and 51). Rows that do not differ: 0.95.
- **One place moves far more than any other:** the edge of an assembly gap beside the centromere, chr3:93,470,355 to
  93,470,365, where the reference holds N and tens of thousands of reads pile up, clipped. A adds 28,882 reads at 8 rows
  there (the largest 13,075, DP 707 to 13,782). Everywhere else in `sv` the largest move is 41 reads. DP at such a place
  means nothing under either option.

## 6. Decision (2026-12-31)

**A: under the sequence judge, a read that misses the position but shows an allele in its own bases counts in DP,
whichever allele it shows.** This is what the judge does today, so no product code changes.

- **The rules path** counts only the ones that show REF or ALT, and keeps that until it is removed. Until then DP can
  differ between the two paths at a row with a third allele; the reference pages say so.
- **RNA** is measured with RNA under the judge (#333), clips staying out there (RJ-18).
- **Tests:** `test_undecided_clipped_reads_stay_out_of_depth` keeps its expectation and now names the rules path;
  `test_the_judge_counts_clipped_reads_that_show_a_third_allele` is its twin for the judge. The twin fails with option B
  switched on in the measuring build.
- **Texts:** RJ-38; `counting-metrics.md`, `read-filters.md`, `glossary.md`; the comment at the gate in `engine.rs`,
  which said that only reads over the position count. `counting-metrics.md` also said that Mutect2 measures depth this
  way: its FORMAT/DP counts informative reads (`DepthPerSampleHC.java`), so the sentence now names `samtools mpileup` only.
