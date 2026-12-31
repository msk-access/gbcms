# #406: the read judge on joined lists (REF reads, the cap, time and memory)

Status: decided 2026-12-25, built 2026-12-25 on `feature/406-ref-beside-neighbours` (section 10), merged 2026-12-30 (#487, 1d005dc8). Time and memory (section 5) have their own plan, `335-joined-memory.md`. Every option below was
measured on copies that are never merged (`harness/r3/builds/cap*`: the engine of `o335r3` plus switches).
New conditions: 1 · HPC batches: 2

**Decided 2026-12-25**

1. **Which reads count REF: rule e** (section 3), an amendment of RJ-25. A listed or found neighbour can explain a change that a read shows. It no longer holds back a read that REF fits as well as any
   allele, unless another allele ties REF with no neighbour or beside the neighbours REF needs, or beats REF beside some set of neighbours. The rule holds on both read paths. Joined lists may be more than 3% slower for it (measured then: 2% over 24 pairs,
   32% at the made-up 105-row cluster; the final build: 7% less and 3% more on the Mac, 5% less and 3% more on x86). This holds for joined lists only; every other arm keeps the 3% bar.
   Accepted 2026-12-28: 5.9% more CPU on x86 at one joined place of eight (place 7), over section 7's bar of 5% a place. It holds for this place and this change only.
2. **The cap stays at 64 sets at one place** (`ZONE_MAX_ALTS`). RJ-27 names what happens past it: the rows of that place are plain alternatives, so one path may take two of them.
3. **Time and memory get their own step under #335**, after this rule. It changes no count (section 5 has its bars).
4. **The rule ships in 6.8.0.** There is no 6.7.1.

The fragment rule stays as it is (section 3, "The other side of it").

**The findings in five lines**

1. **The fault:** beside a listed insertion that copies the sequence around an SNV, plain REF reads are not counted as REF. ALT is right, so the VAF is too high: at the worst row 1.30% where it should be 0.21%.
2. **It is in the default path too, and in release 6.7.0:** at 72 SNV rows of these lists it loses 27,246 REF reads, more than half of their REF.
3. **Rule e** (section 3) is the repair. It gives those reads back, moves no ALT read count on any set, and breaks no test.
4. **The cap stays at 64** (section 4).
5. **Time does not grow exponentially:** at worst it is about the square of the rows. **Memory does double** with each length change near a very long insertion, up to the cap. Both get their own step that changes no count (section 5).

A **joined list** is one variant list made from many samples and counted on each sample's BAM (a cohort
fill-out). A **neighbour** is a listed row near the row being counted (X), at every place its change can sit in the
sequence, or a nearby change the reads showed (a found change).

## 1. The class

- **Reads:** at a row X, plain REF reads: they read the reference base at X with confidence and carry no change. Beside a
  neighbour N that repeats the sequence around X (a tandem duplication), such a read also fits a
  second sequence without a mismatch: "N and X's ALT together", where X's changed base lies in the other copy, which the
  read never reaches.
- **What happens today:** REF and ALT tie, so the read is depth only. The ALT count stays; REF falls, and the VAF rises.
- **How many:** N can lie on either side of X, so two groups tie: the reads that end inside the copy and the
  reads that start inside it. Together that is about **N's length ÷ the read length** of the reads over X. A plain string test
  with no gbcms code gives 91% for a 90-base insertion and 100-base reads; the judge loses 90% there on our BAMs.
- **It does not need N in the sample.** One listed N from any other sample is enough.
- **Principle:** a neighbour only explains a change the read shows. It never argues against REF at a read that shows none.
- **Invariants:** 7, kept by a rule that reads only the read's own bases; 1, each read is judged alone;
  2, the quality gate is not touched.
- **DNA and RNA:** the judge refuses RNA in this build (#333), so RNA counts do not change. The class is a property of the
  haplotypes, so the RNA judge would inherit it: one decision for both, and #333 carries the same tests.

**A real row** (the worst one: an SNV beside 25 listed insertions, summed over 34 BAMs, depth 29,645):

| | Default path | Judge today | r | n1 | d1 | **e** |
|:--|--:|--:|--:|--:|--:|--:|
| REF reads | 29,146 | **4,627** | 11,511 | 12,870 | 26,071 | **28,452** |
| ALT reads | 60 | 61 | 61 | 61 | 61 | 61 |
| VAF | 0.21% | **1.30%** | 0.53% | 0.47% | 0.23% | **0.21%** |

With this row alone in the list, today's judge counts 28,854 REF. So e brings the joined list back to within 1.4% of the row alone.

**Worked example** (made-up sequence, 100-base reads, depth about 1,000; N is a 60-base duplication, X an SNV
25 bases inside it; `harness/r3/syn406_u.py`). (REF, ALT):

```text
reference      ....|=========copy=========|......        X at *
                         *
REF + N        ....|====*====N====|====*====|......      a REF read lies on this one: no change at *
N + X's ALT    ....|====*====N====|====A====|......      reads that end in the first copy fit it whole
X's ALT + N    ....|====A====|====*====N====|......      reads that start in the second copy fit it whole
```

| What the sample holds | Both listed, today | d1 | **e** | Default path |
|:--|--:|--:|--:|--:|
| X het, no N | **212**, 504 | 519, 504 | 519, 504 | 519, 504 |
| neither | **384**, 0 | 1,020, 0 | 1,020, 0 | 1,020, 0 |
| N het, no X | **421**, 0 | 1,041, 0 | 1,041, 0 | 1,209, 0 |
| N and X on one molecule, het | **185**, 490 | 651, 490 | 651, 490 | 651, 490 |
| N and X on two molecules | **222**, 503 | 549, 503 | 549, 503 | 706, 503 |

In the third and fifth row e stays under the default path on purpose. Those reads **show N themselves**, but read only one of its two copies. X's
changed base could lie in the copy they do not read, so their bases cannot tell, and the tie stays (RJ-25).

**On our own BAMs** (tier: IMPACT and ACCESS slices; eight places; each place's list joins the rows of every sample that has one there;
243 BAM and list pairs; one thread). REF reads at SNV and MNV rows:

| Place | Rows' depth | Default path | Judge today | Rule e |
|:--|--:|--:|--:|--:|
| 25 insertions of 15 to 90 bases (34 BAMs) | 157,852 | 155,329 | 110,017 | 154,545 |
| the seven other places (209 pairs) | 4,116,435 | 3,990,611 | 3,594,933 | 4,016,487 |

**The default path loses REF too.** It hands an SNV row to this judge where a listed indel meets the row's site (RJ-25, 2026-11-03). Two of the
eight places have such rows: 72 of 5,309 SNV row counts. Release 6.7.0's engine gives the same REF sums there. The reads' own bases (a plain pileup, no gbcms code, mapping and base quality 20) say who is right:

| The 72 rows | REF | ALT |
|:--|--:|--:|
| The reads' own bases | 52,216 | 277 |
| Default path and 6.7.0 today | **22,674** | 264 |
| Default path with rule e | 49,920 | 264 |

Rule e is never above the reads' own bases at any of these rows. That is why the "Default path" column above is too low at those two places, and e is above it.

## 2. What already touches it

- **RJ-25 (3), decided 2026-11-02:** "An allele past the read's end, or before its start, does not contest it." The code applies
  this only where REF ties with *another* allele (`judge/decide.rs`, `conclude_margin`, `reaches_state`), not with X's own ALT on a neighbour's
  haplotype. Rule e is an **amendment** of RJ-25, not the rule as decided: it also says beside which neighbours the alleles are compared.
- **The page's principle** (`read-judgment.md`): the contexts "only explain the read's other differences, so they never pass
  for the row's allele".
- **RJ-28:** a count must not "depend on which rows were listed, not on the read's bases". Today REF does.
- **RJ-34 (`TIED_WITH`), kept:** a read that shows a change which fits X's ALT and a listed neighbour alike is held back and
  named. The rule does not touch it: on the 243 pairs the text is the same at all 76 rows that carry it.
- **RJ-35 (the read-need test):** a *found* change that respells a candidate is left out where 2 reads and 5% do not need it.
  It scores reads on its own (`haplotypes.rs`, `needed_by` → `call`), so rule e cannot change which neighbours take part.
- **RJ-36 (4), the mate's call:** see "The other side of it", section 3.
- **Rejected before; not to be offered again:**
  - deciding that a listed allele is absent because no read shows it (REJ-20261031-001; it breaks invariant 7). An idea of
    2026-12-24 ("leave such rows out of a site") is this one, so it is withdrawn;
  - the own-gap rule for every state (REJ-20261102-001);
  - other read-need shares and any sample or cap of the reads for speed (REJ-20261114-001, -002).
- **Code:** `judge/haplotypes.rs`: `build_core` (:2515), `needed_by` (:1647), `settle` (:2881), `state_graphs` (:3326), `ZONE_MAX_ALTS`
  (:3314); `judge/decide.rs`: `score_states` (:620), `decide` (:369), `conclude_margin`.
- **Tickets:** #406 (the cap), #331 (the judge as the default), #335 (speed), #306 and #401 (the read-need shares), #333 (RNA).

**Survey** (2026-12-24, Fable; the report with its links is kept in `harness/r3/survey406.md`; [C] read in code, [D] documented):

| Tool | Neighbours it uses | A read that fits REF and "neighbour + ALT" | Bound |
|:--|:--|:--|:--|
| GATK HaplotypeCaller, Mutect2 | each given allele is put alone into the best 5 haplotypes, so two given alleles are not joined [C] | not counted unless the best allele leads by 0.2 (log10) [C] | 128 haplotypes |
| Octopus | every candidate, in every combination [D] | a prior prefers the haplotype with fewer variants [D] | 200, then pruning, then the region is skipped |
| freebayes | the input alleles [D] | the read is shared out over the haplotypes it fits [D] | best N, off by default |
| Strelka2 | every forced and candidate indel up to 49 bases [D] | needs P of at least 0.51 for one allele [C] | 5 indel changes a read |
| GraphTyper2, Paragraph, SVTyper, Delly | each site alone [D] | GraphTyper2: supports both; others not documented | read caps |
| DeepVariant, vg sampling | only haplotypes this sample's reads show [D] | lies on the better of two | 2; 4 or 32 |
| GetBaseCountsMultiSample (C++) | none [C] | REF, by the base at X [C] | none |

By their documents, no surveyed tool lets a listed variant from another sample argue against a plain REF read, and none names a loss of REF from a long list.
VarDict and its rewrites (VarDictJava, vardictcpp), LoFreq and bam-readcount take regions or places, not a list of alleles, so they cannot show this fault. Not surveyed: fgbio and the RNA tools (the judge refuses RNA here).

**Five tools were run** (2026-12-25, `harness/r3/tools406/`): bcftools 1.24, freebayes 1.3.10, Strelka2 2.9.10, GATK 4.6.2.0 (HaplotypeCaller and Mutect2) and Octopus 0.7.4. Each had the
made-up samples of section 1 three times: with X alone in its list, with N too, and with 25 insertions (15 to 90 bases) that no sample holds. A second set of samples has an N of 40 bases.
(REF, ALT) at X, in the sample with X het and no insertion:

| | X alone | + N of 60 bases | + N of 40 bases | + 25 insertions |
|:--|--:|--:|--:|--:|
| bcftools, freebayes, GATK, Octopus | 519, 504 | 519, 504 | 519, 504 | 519, 504 |
| Strelka2 | 519, 504 | not used: over its limit of 49 bases | 446, 430 | 375, 342 |
| Judge today | 519, 504 | **212**, 504 | **293**, 504 | **0**, 504 |
| **Rule e** | 519, 504 | 519, 504 | 519, 504 | 519, 504 |

- **No tool shows our fault**, where REF falls and ALT stays. Four keep every read.
- **Strelka2 does lose reads, but on both sides.** It cuts off the end of a read that fits two ways: 144 REF and 162 ALT reads with the 25 insertions, traced read by read, which is the whole gap. Its VAF
  goes from 49% to 48%; ours goes to 100%. To hold back ALT reads as well would cost us true ALT reads, so it is not an option here.
- **Where the sample really carries N and X on one molecule, the tools differ:** see "The other side of it", section 3.
- Octopus prints no row where X is absent. It loses REF only if it is made to report every candidate (`--min-variant-posterior 0`): then it must call an insertion the sample does not have. The table has its default.

**What the survey covers:** decision 1 (the two tables) and the bounds of decision 2 (the last column of the first, read and not run). For decision 3 only our own engine was measured. Decision 4 is about our releases.

## 3. Decision 1: which reads count REF

| | Rule in one sentence | Invariant 7 | New conditions |
|:--|:--|:--|--:|
| A | Keep today's rule | pass | 0 |
| r | RJ-25 (3) as coded today, also for X's own ALT: a rival the read does not reach does not contest REF | pass | 0 |
| n | RJ-35's read-need test on listed neighbours too (n1: 1 read; n5: 2 reads and 5%) | weak: other reads decide whether a listed row takes part | 1 |
| d1 | A read that REF fits as well as any allele does, with **no** neighbour, is REF | pass | 0 |
| d | As d1, and where REF needs neighbours, the alleles are compared beside REF's neighbours only | **breaks it**, see below | 0 |
| **e** | As d1, and where REF needs neighbours, the read is REF only if REF wins beside them **and no other allele beats REF beside any neighbours** | pass | 1 |

**Rule e in steps.** It acts only on a read that today ends as a tie and that REF fits as well as any allele does. "Wins" and "beats" mean by the
judge's margin (`DELTA`, 4). A neighbour always means the whole row, at every place it can sit.
Every scoring of these steps covers the same stretch of the reference, the one the read reaches with all its neighbours, and all of it (no band around the read's place).

1. If another allele ties REF on a path with no neighbour, the tie stays.
2. Score the read with no neighbour. If REF fits as well as the best score did, and wins, the read is **REF**.
3. Otherwise take the neighbours on REF's best path, and drop each one REF does not need. If REF does not win beside the rest, the tie stays.
4. Look for a set of neighbours beside which another allele, which fits as well as the best score did, beats REF. If one set speaks for a rival, the tie stays.
   Beside all the neighbours REF needs there is none, so such a set lacks one of them: leave out each neighbour REF needs, then each one it needs beside what is left, while a rival still fits as well.
5. Otherwise the read is **REF**.

**The search in step 4 has a hard stop.** In theory the sets double. So it stops after about 400 scorings, the tie stays (today's result), and a debug line says so. On our
data it is far from that: at most 19 scorings for one of 334,256 reads (243 pairs, section 10). On HG002 three of 1.27 million read calls pass the stop.

**Why no ALT read can change under r, d1, d and e:** each acts only on a read that REF fits as well as anything does. An ALT call needs the ALT to
win by the margin. So no such read was ALT, and none becomes ALT. (n is different: it changes which neighbours take part.)

**Why d and r are out.** Both turn reads of X's own molecule into REF, and both break the same 6 decided contract tests. On chr3 (`test_a_reads_context_is_chosen_whichever_allele_it_holds_at_x`), a read of X's own molecule fits "X's ALT and
the rows of its molecule". It also fits "REF and the rows of the *other* molecule". Option d looks only beside the second set, so 8
of these reads, held back today, became REF. Rule e also looks beside the first set, where the ALT wins, so the read stays a tie.

**Counts** (the 243 pairs, every option; SNV and MNV rows; ALT at insertion and deletion rows moves under none of r, d1, d and e):

| | REF, the 25 insertions | REF, the seven others | ALT, both | Rows over 5% under the default path (of 6,235 with 100+ REF) | of them in samples with no neighbour of their own |
|:--|--:|--:|--:|--:|--:|
| Default path | 155,329 | 3,990,611 | 35,456 | - | - |
| A, today | 110,017 | 3,594,933 | 35,771 | 1,422 | 1,221 |
| r | 134,797 | 3,778,317 | 35,771 | 1,196 | 1,013 |
| n1 | 120,397 | 4,017,901 | 35,690 | 81 | 27 |
| d1 | 150,818 | 3,990,156 | 35,771 | 277 | 196 |
| d | 155,249 | 3,996,070 | 35,771 | 205 | 167 |
| **e** | 154,545 | 4,016,487 | 35,771 | **21** | **0** |

The 21 rows left under e are all in samples that carry a listed insertion or deletion near the row themselves: the honest tie of the worked example's third row.

**Safety**

| | A | n1 / n5 | r | d1 | d | **e** |
|:--|--:|--:|--:|--:|--:|--:|
| Whole Python suite: judge path; default path | 188 fail (the known ones, #332: 201 in November, the drop is not traced); 0 | - | **6 more; 6** | the same 188; 0 | 6 more; 6 | **the same 188; 0** |
| Rust suite, 659 tests: failures | 0 | 4 | 1 | 0 | 4 | **0** |
| HG002 (v2dbq20) SNV: true-ALT reads called REF, set c246; set tr | 64; 0 | 64 / 64; **4 / 4** | **80**; 0 | 64; 0 | **72**; 0 | 64; 0 |
| HG002 SNV: true REF reads called REF, c246; tr | 5,621; 3,579 | 5,584 / 5,562; 3,555 / 3,548 | 5,651; 3,588 | 5,626; 3,585 | 5,655; 3,594 | 5,635; 3,590 |
| HG002 SNV: true REF reads called ALT, c246 | 13 | **167 / 216** | 13 | 13 | 13 | 13 |
| HG002 insertions and deletions (c246, tr, sub61, sv) | - | same | **10 more ALT reads called REF** (sv not run) | same | 2 more ALT reads called REF | same |
| One sample's own list (861 runs, 25,865 rows): rows changed; REF gained; ALT changed | - | n5: 35; 250, -365; **400** | 84; 581; 0 | 25; 401; 0 | 42; 599; 0 | 41; 548; 0 |
| The same lists on the default path: rows changed | - | - | - | 0 | - | 0 |

**A check with no gbcms code** (`harness/r3/oracle406/`): six random made-up samples, error-free reads, 3 to 6 rows inside 30 bases at most places. A plain string
search decides beside which sets of neighbours each read fits as REF or as a rival. "Row alone" is today's judge with only that row in the list, so with no neighbour. Reads that today's judge holds back,
and how many of them each option calls REF:

| By the string search | Held today | Row alone | d1 | e, first form | **e** | Default path |
|:--|--:|--:|--:|--:|--:|--:|
| REF by rule e's words | 12,088 | 10,309 | 9,222 | 10,098 | **10,095** | 9,647 |
| REF and a rival tie beside every set: REF is wrong | 19,608 | 6,044 | 78 | **870** | **92** | 4,855 |
| REF does not fit, or a rival wins beside a set: REF is wrong | 31,389 | 3,124 | 3 | 14 | **7** | 1,839 |
| REF and a rival tie with no neighbour: REF is wrong | 25,355 | 102 | 42 | 42 | 42 | 95 |
| Only REF fits | 13,071 | 2,622 | 17 | 124 | 57 | 2,919 |

- **Row 1 is the fault, and e repairs 98% of it:** of the 10,309 reads that are REF with their row alone, e calls 10,086 REF. The other 1,779 are held even alone, so no neighbour causes them.
- **Rows 2 to 4 are the harm:** e calls 141 of 76,352 such reads REF; the default path calls 6,789.
- **Row 5 is what e does not repair:** 2,569 reads that are REF alone stay held, as today. In the three samples looked at, 95% of them show a listed insertion or deletion themselves, and 93% are at insertion,
  deletion or complex rows. That is a dense place read by a read that carries a change, not this plan's class. Not traced further.
- ALT calls are the same 68,282 under today, d1 and e. The first form held a neighbour at one place only; the review found it (section 9), and e now takes the whole row.

**What the results say**

- **e is the only option that gives the reads back in every sample that does not carry the neighbour**, keeps every decided test and harms no HG002 read.
- **d1 is simpler but not enough.** It misses reads that show another listed change (a germline SNV next to the insertion is enough): 196 rows stay more than 5% low, the worst at 46% of the default path.
- **r is the rule already in the code, carried over as it is.** It gives back about half, and on HG002 it calls 26 more reads of ALT molecules REF (reads held back today).
- **n is worse than today:** other reads' votes drop a listed row that is really there, and REF reads turn into ALT.
- **One sample's own list hardly moves:** 41 of 25,865 rows, REF only. Over these 41 rows REF goes from 28,895 to 29,443; the default path has 29,925. The largest is 283 to 412 REF beside 135 ALT (default path 424).
- **It holds at other base-quality limits** (31 pairs): at `--min-baseq` 0, 10 and 30 REF is 373,395, 373,095 and 322,911 under e; 370,568, 370,276 and 320,312 on the default path; 326,923, 326,651 and 280,252 today. ALT is the same as today at each.

**Decided 2026-12-25: e**, as an amendment of RJ-25.

**The other side of it**

- **A molecule that carries N and X, with a read that ends before X's changed base.** The read has REF's bases and shows no N, so it counts REF. Its bases alone cannot tell it from
  REF. In the example (N and X on one molecule, het) the VAF is 0.43 with e and on the default path; it is 0.73 today, and the truth is 0.50.
  The tools split here. REF at X with both listed; 486 reads truly come from the molecule without N and X:

  | N | freebayes, bcftools, rule e | Strelka2 | GATK, Octopus | Judge today |
  |:--|--:|--:|--:|--:|
  | 60 bases | 651 | 651 (N not used) | 326 | 185 |
  | 40 bases | 561 | 419 | 419 | 278 |

  GATK, Octopus and Strelka2 leave such reads out because *other* reads of the sample show the insertion. Our rule may not ask other reads (invariant 7, REJ-20261031-001). So e counts 75 to 165 REF reads too many
  here, and today's rule 208 to 301 too few. GATK then reports no read at all for X's own ALT.
- **ALT fragments can fall, though ALT reads cannot.** Where one mate is ALT and the other becomes REF, the decided fragment rule weighs them (`fragment.rs`, `resolve`).
  Made-up pairs with N and X on one molecule: 85 ALT fragments today, 68 under e, 43 on the default path, of 100. On the 243 real pairs one
  fragment moves (550 to 549). **The fragment rule stays.** The alternative, "a REF by rule e gives way to an ALT mate" (as RJ-36 (4) does at MNV rows), adds a second condition for one real fragment.
- **The mirrored loss stays.** Where a listed neighbour holds X's own changed base, ALT reads tie with it and are named `TIED_WITH` (RJ-25 (2), decided). In a made-up sample with X het, ALT is 33 where 50
  reads carry it, today and under e. On the 243 pairs it is small: 12 ALT reads under the default path in 5 rows, 327 above it in 91 rows.

**Its cost** (one run at a time, taking turns, a quiet Mac):

| | Today | Rule e |
|:--|--:|--:|
| 24 joined pairs, two rounds, CPU s | 182.4 | 186.0 (+2.0%; by place -4% to +4%) |
| Chromosome 3's centromere, 4 rows of up to 10,402 reads | 85.0 | 85.1 |
| A made-up cluster of 105 rows (`test_a_105_row_cluster_with_indels_is_judged_whole_in_bounded_time`, limit 120 s) | 18.9 | 25.0 (+32%) |
| Peak memory, the 243 pairs | 239 MB | 308 MB |

A joined list over 5 s can be more than 3% slower. That is accepted for joined lists only (2026-12-25).

## 4. Decision 2: the cap (`ZONE_MAX_ALTS`, 64)

**What it is:** where listed rows sit at one place, the judge lays one copy for each set of them that can lie together, up to 64 sets. Past that the rows are
plain alternatives, so one path may take two changes at one place. It counts sets; it is not a memory limit.

**What it does** (the 34 BAMs of the 25 insertions, the only place that passes it; a copy with the cap at 4,096 never does). The ACCESS places never pass it (21 pairs, 0 rows differ):

| | Rows whose counts differ, cap 64 against 4,096 | CPU |
|:--|--:|--:|
| Today's rule | 28 of 1,020, all REF; up to 93% of a row's REF reads lost | 1,205 → 1,753 s |
| Rule e | 6 of 1,020; 2 of them in REF | 1,043 → 1,355 s |

So rule e takes away most of the cap's harm.

| Option | What it does | Cost |
|:--|:--|:--|
| **Keep 64, name the fallback in RJ-27** | the ticket's item 2, second half | none |
| One decision per site (the ticket's item 1) | every state graph of a row is laid by the same rule | more rows take the fallback; it moves counts, so it needs its own measurement |
| A higher cap | the 2 rows | 30% more CPU at that place; a weaker bound |

**Decided 2026-12-25:** keep 64 and name the fallback in RJ-27: "past 64 sets the rows of one place are plain alternatives, so a path may take two of them".

## 5. Decision 3: time and memory

The operator's rule (2026-12-24): time and memory must not grow exponentially.

| What grows | Time | Memory | Shape |
|:--|:--|:--|:--|
| Insertions listed at one place, 1 → 25 (3 BAMs, today; e is within 15% of it) | 1.7 → 72 s | 74 → 175 MB (272 with e) | at worst about the square of the rows |
| Length changes within a read of a 401-base insertion, 0 → 6 (HG002) | 0.3 → 1.1 s | 84 → 487 MB | **doubles with each, up to the cap**; 103 MB at 7 |
| The same at a 22.7 kb insertion, 2 → 6 | 24 → 116 s | 0.5 → **4.0 GB** | the graph **doubles with each, up to the cap** |

- **The doubling is not from rule e and is bounded by the cap, but it is exponential up to there.** None of the 861 own-list runs reached it (the masks were laid once, with no nearby change).
- **Exact ways out, neither tried:** do not copy the inserted bases that no read can reach from the anchor; share the copies whose masks are equal.
- **The time:** each insertion row holds every other insertion as a rival: 22 state graphs a row at 25 insertions. Many are equal from row to row.
  Counted, not timed (`joined406_share_grow.py`): 562 graphs, 93 different ones; scoring each once would cut the work 5.2 times there, and 1.0 to 1.5 times at the seven other places.
- **The ticket's item 3** (time 5 and 6 changes, compare with the C++ tool): timed above. Not compared: the 401-base runs are under the 5 s the bar starts at.

**Decided 2026-12-25:** the count rule first. Then one step under #335 with two exact parts: no doubling in the copies, and one scoring for equal graphs. Its bars, set now: every
count equal on every set; memory at 6 changes at most 2 times that at none; no arm more than 3% slower.

## 6. Decision 4: when users get it

Release 6.7.0 has the fault on the default path. One sample's own list does not show it there: none of 25,865 rows moves on the default path.

| Option | For | Against |
|:--|:--|:--|
| **In 6.8.0, with a line in its notes** | one build, one gate; the rule gets the whole cycle's tests | 6.7.0 users keep the fault until then |
| A patch release 6.7.1 | faster | the judge changed a lot since 6.7.0 (speed work), so the fix is built and tested twice |

**Decided 2026-12-25:** 6.8.0.

## 7. The build

1. **The register:** the amendment at the start of RJ-25's row (the steps of section 3, the real row, the worked example); the cap's fallback in RJ-27's row. The pages that follow: `read-judgment.md`,
   `allele-classification.md`, `qc-flags.md`; a changelog entry that says the default path's REF rises at such rows.
2. **Red tests first** (each fails today):
   - the five rows of the worked example; X on either side of N; reads that end in the copy, and reads that start in it;
   - a deletion X and an insertion X beside a neighbour; REF that needs a listed SNV and has a listed duplication beside it; a found (unlisted) neighbour;
   - an SNV row on the default path beside a listed insertion;
   - a mate pair, one ALT and one REF by the rule: the fragment rule's result is pinned.
3. **Tests against too much REF** (they pass today and must stay so): every molecule carries X and the reads end inside N; an insertion that can sit at two places; a masked base at X stays depth;
   RJ-34's worked example (60 reads held back and named); RJ-28's twin; RJ-35's five; the long-insertion windows (RJ-23). The string check of section 3 becomes a random test.
4. **The code:** `score_states` scores as today; only a tie that REF fits runs the steps. This order keeps V's shortcut, so the three Rust tests that count its use stay green. The graph with no neighbour is laid once
   for each row. The switches of the copy do not come along.
5. **The bound:** one test counts the scorings of a read beside twenty listed copies (at most 6), one those of a held read that shows twelve listed SNVs (at most 2), and one shows that the tie stays past the stop.
6. The whole gate, then the sets of section 3 again on the final build. **No existing test's expectation changes.**

**Bars, fixed now**

- No ALT read count changes on any set. ALT fragments on the 243 pairs: 1 lower, no more.
- REF at SNV and MNV rows: at every place at least 99% of the default path; every row more than 5% under it is in a sample that carries a listed length change near it.
- Not too much REF: at most 0.5% of the reads in each of the string check's rows 2 to 4 become REF (92 of 19,608 at most now); at the 72 default-path rows never more REF than the reads' own bases.
- HG002 truth (v2dbq20), every set: no more true ALT reads called REF than today (c246: 64).
- The reads held back and named: the same `TIED_WITH` text at all 76 rows. mFSD: the ALT size set is the same; no p-value crosses 0.05.
- The final build equals the copy (`capu`, `de7`) read by read. A read that differs is traced against the steps of section 3.
- Time: the speed kit's arms at most 3% slower; the 24 joined pairs at most 3% in sum and 5% at a place; the 105-row cluster at most 1.4 times today's, run side by side (above that it comes to the operator). Memory at most 2 times.

**Effects map**

| Place | Effect |
|:--|:--|
| Main read loop, judge path | changes: REF, depth only, partial evidence |
| Per-transcript loop, ASJD, RNA | unchanged: the judge refuses RNA |
| Default path | changes only at the SNV rows it hands to the judge: 72 rows of the joined lists, +27,246 REF; 0 of 25,865 own-list rows. Without a FASTA those rows use the rules, as today |
| REF at insertion and deletion rows | changes a little: +10 of 1,308,000 reads |
| VAF, strand bias | follow REF: `vaf` moves at 234 of 8,877 rows |
| Fragment counts | REF fragments rise; 1 ALT fragment fewer |
| Depth (`total_count`) | +29 reads at 28 rows: reads that were left out are now REF |
| `partial_alt`, `any_alt` | fall where the tie was with another allele (62 to 23 reads at 36 rows). By reading, a read can also gain it: the review saw +1 in a random sample |
| Flags ([QC flags](../../reference/qc-flags.md)) | `PARTIAL_DOMINANT` goes at 25 rows and comes at 1; `UNEXPLAINED_READS` comes at 1; `TIED_WITH` the same |
| Sibling claims (tract clusters) | unchanged: the judge weighs the site's alleles itself |
| mFSD (48 runs, 585 rows) | REF columns move at 94 rows, the ALT set at none; the ALT against REF p-value at 8 rows, none crosses 0.05 |
| Observations export, `gbcms merge` | follow the counts |
| MNP rescue (opt-in) | its gate is `partial_alt` > ALT (`pipeline.py`), so it can close where `partial_alt` falls: a test at the build |
| Writers' columns, Nextflow | unchanged |

## 8. What this cannot see

- **No truth for the joined lists on our own BAMs.** There the default path and the reads' own bases are the yardstick; the made-up samples and HG002 carry the truth.
- **HG002's lists hold few long duplications beside an SNV**, so its gain is small (25 reads). It shows safety, not size.
- **cfDNA is thin:** the ACCESS set's own places (21 pairs) hold short insertions. There e gives REF 929,935 at SNV rows, 929,715 on the default path and 929,548 today; ALT is 118, 117 and 118. CPU is level (883 s, 882 s today) and the peak is 489 MB (479 today).
- **RNA:** the judge refuses it in this build. **WES:** no list holds an insertion of 15 or more bases near another change.
- **Reads that carry a change in a dense place** (row 5 of the string check) stay held where the default path often calls them REF. On our BAMs its size is not measured apart; at SNV and MNV rows, whatever costs a row more than 5% is in the 21 rows of section 3.
- **A whole cohort's list:** the largest place here joins 25 insertions. The census of the study files is for the operator to read.
- **x86:** every time above is from this Mac. The speed floor lets HPC decide where the two disagree, so the final build is timed there.

## 9. Review

Two reviewers (Opus, 2026-12-25) read the draft against the code. One tried to break the rule with 700,000 made-up read calls; one read the whole plan. Both said: right direction, not ready. What changed:

| Finding | What was done |
|:--|:--|
| The first form of e held a sliding insertion at one place, so it called REF on reads that truly tie | reproduced (870 reads), fixed (92), and the string check now covers it |
| A simpler wording (REF wins by the margin with no neighbour) called REF where the read cannot tell | dropped |
| "ALT cannot change" is wrong for fragments | corrected; a bar and a test added |
| The options were not run on the same sets; the cap and base-quality numbers came from a shorter check | r, d1, d and e now ran on the same sets (the tables mark the few cells left out); cap and base quality rerun with e |
| "Not exponential" left out the memory doubling and the search inside e | both named and bounded (sections 3 and 5) |
| The build could not be written from the text | the steps, the order and the tests are spelled out (sections 3 and 7) |
| e is not "RJ-25 as decided" | now called an amendment |
| Effects missing: mFSD, fragments, flags, rescue, docs | measured or named (section 7) |

After the review the string check got its control (each row alone). It showed the reads that e leaves held (row 5 of its table), which the draft did not name.

## 10. The build and its results

Built 2026-12-25 on `feature/406-ref-beside-neighbours`: `ref_beside_neighbours` in `rust/src/counting/judge/decide.rs`, with `Site::neighbour` and `Site::graphs_beside` in `haplotypes.rs`, and `on_every_best_path` and `Graph::reaching_as` in `graph.rs`.

**What differs from section 7**

- **Insertion and deletion rows lose nothing today**, so no red test exists for them. An insertion that ties there can slide over X. The judge then holds it as another allele at the site, not as a neighbour.
- **The found case is an SNV nobody listed**, for the same reason.
- **The copy made one check more than the decided steps:** where REF did not win with no neighbour, it also had to win beside its own neighbours before any was dropped. The build follows the decided text.
  This is the only cause of the reads that differ from the copy in the made-up samples (below).

**The first independent review** (Opus, 2026-12-25, on the code) found three faults. Each was reproduced, got a test that failed, and was fixed:

| Finding | Fix |
|:--|:--|
| An insertion found in the reads was held at one place only, so REF at an MNV row depended on whether that insertion was listed (235 against 218 reads) | listed or found, a neighbour is now every row that spells the same change |
| Reads that carry an SNV beside 25 insertions took 4 to 25 s | the search of step 4 has a new form (0.2 to 0.9 s; 0.4 to 0.5 s before the rule) |
| At rows beside an insertion of 50 bases or more, the second look lost the shift of the masks | the second look now lays the masks as the first one does |

**The search in its new form.** Beside all the neighbours REF needs, REF fits as well as anything. So a set that speaks for a rival must lack one of them. The search leaves out each neighbour REF needs, then each
one it needs beside what is left, until no rival fits as well or one beats REF. The stop at 400 stays and counts every scoring.

**One shortcut, added for the 105-row cluster.** There the rule first took 2.06 times today's CPU, over the bar of 1.4: 5,219 reads asked for 102,731 scorings, about 20 each, and all but 5 stayed tied. Each neighbour a read shows was tried alone.
Now one full scoring walks every best path of REF. A neighbour on all of them is needed beside any others, so it is not tried. If a rival ties REF with such neighbours alone, the tie stays at once.

**The second independent review** (Opus, 2026-12-25, on the shortcut) confirmed the walk and found one fault: at an insertion of 50 bases or more, past the cap of 64 sets, the graphs beside fewer neighbours laid the guard's masks in
another way than the first graphs. So the shortcut and the full search could give other scores (the call was depth only both ways). It was reproduced and fixed where those graphs are laid; the same layout serves `TIED_WITH`.
Two limits stay. Past the stop of 400 a read can now be settled that the longer search left tied, because it needs fewer scorings. Past the cap, two neighbours that cannot lie together may tie the read.

**One reach for every set, and no band.** On HG002 the old and the new form of the search differed at 10 read calls of set sub61. The trace showed a fault older than both forms. The stretch of the reference a read is scored over (its
reach) grows with the length changes of the neighbours in the graph. With neighbours left out it was shorter, so a path that takes none of them could lose its score. REF or the rival then lost for a reason that is not in the read's bases.
Now every graph beside fewer neighbours keeps the reach of the first graphs.

**The third independent review** (Opus, 2026-12-25, on that fix) found that the band had the same fault. A band around the read's own place stands or falls by the rows in the graph, so beside fewer neighbours it can hide a path that is seen
beside more. The review made a read that was REF and is a true tie: it fits a copy of the stretch near X as well. Now the rule's own scorings use no band (`GraphRead::unbanded`): the full programme over one reach gives a path one score.
The read's first scoring, which every read gets, is as before. Each of the two faults has a test that failed.

| Form | CPU against today, 24 pairs | Answers that differ from the scoring with no band |
|:--|--:|:--|
| one reach, each graph its own band width | +0.5% | 22 of 11,438 tied reads on four of our runs |
| one reach, the first graphs' band width | +4% | 0 of those 11,438; 62 of 501,027 on HG002 |
| **one reach, no band (built)** | +7%; with the shortcuts below **-7%** | 50 of 501,189 on HG002 (below) |

With it, the old and the new form of the search agree at 501,186 of 501,189 tied HG002 reads. At the other three the new form passes the stop of 400, so the tie stays, as decided.

**The 50 reads** are those whose answer changes when the read's *first* scoring has no band either (46 are REF now and a tie then, 4 the other way). 22 of the 46 were traced (sets sub61 and tr):

- **20 have the same scores both times.** REF fits them equally by two sets of neighbours, and step 3 weighs the set that its traceback names. One set gives REF, the other a tie. No set speaks for a rival.
- **2 have another score:** the first scoring's band hides a better path for both alleles. That band is today's, for every read, and stays.

**The speed kit stopped the build.** Without a band, four arms with samples' own or HG002 lists were over the 3% bar, and the operator's leave for more time holds for joined lists only. So the rule got exact shortcuts:

- **A sure tie is not scored again.** Another allele whose best path takes only neighbours REF needs ties REF beside them. Most held reads end there.
- **REF is asked alone** where only its score matters: one state in place of three or four.
- **The certificate** (`graph/cert.rs`), which gives the full programme's own score, ends and path where the read scores -8 or more, now serves these scorings and every read with no band.
- **`TIED_WITH` has today's reach again.** The rule's reach had cost it 2% on two arms, and changed its text at 11 HG002 rows; all 11 have today's text again.

| CPU against today | Before the shortcuts | Final build |
|:--|--:|--:|
| HG002 tandem repeats (`hg002_tr`, 55 s) | +20.3% | +1.4% |
| HG002 adjacent pairs (`hg002_c246`, 12 s) | +12.7% | +2.1% |
| HG002 structural changes (`hg002_sv`, 1,443 s) | +6.5% | +2.3% |
| IMPACT tumour lists (`panel`, 7 s) | +3.6% | +0.6% |

**The fourth independent review** (Opus, 2026-12-25, on the shortcuts) compared the rule with and without them on 1.86 million made-up reads. It found one fault: past the cap of 64 sets, one path may take a neighbour at both ends of its run. The
first shortcut took such a path for a sure tie, but beside that neighbour alone no path can do so. The read was depth only where the rule says REF (332 of the reads, nearly all at sites past the cap; no ALT call moved). Now a path whose rows cannot lie
on one molecule is no sure tie (`Site::lie_together`), and the case is a test that failed. After the fix 0 of 2,142,000 made-up reads differ, 275,576 of them where the masks lie by copy. No real list had moved by the fault.

**The shortcut changes no answer:** with the cap lowered to 2 sets, so that both paths are reached, 591,937 made-up read calls a path (960 sites) are the same with and without it.

**The shortcuts change no count:** the final build and the one before the shortcuts agree at every count of every set below (the 243 joined pairs, 861 own-list runs, HG002, ACCESS, mFSD, the made-up samples), on both read paths.

**Results of the final build**

| Set | Against the copy |
|:--|:--|
| The 243 joined pairs, 8,877 rows | judge 3 rows differ (REF 2 lower in all); default path 1 row (REF 1 lower) |
| IMPACT and ACCESS lists, the across set, WES (861 runs, 27,139 rows) | judge 8 rows differ (REF 16 lower in all); default path 0 |
| ACCESS (21 pairs, 2,689 rows), both paths; mFSD (24 runs, 585 rows) | 0 rows differ |
| HG002 (4 sets, 23,210 rows) | judge 133 rows differ: REF 72 up, 89 down, ALT at none; the truth scores are the same as the copy's, with no new REF at a true ALT read; default path 0 |
| String check, six samples: ALT; REF where the text says REF | 68,282, the same; 10,102 (copy 10,095) |
| String check: REF where it is wrong (rows 2 to 5 of section 3's table) | 92 of 19,608; 7 of 31,389; 42 of 25,355; 57 of 13,071: the same as the copy |
| 31 noisy samples (errors 0.4%, 3% low base quality), 759,838 read calls a path | default path 0 differ; judge path 38 reads, all held by the copy and REF in the build |

**The numbers a user sees, on the final build**

| | Today | Final build | Default path |
|:--|--:|--:|--:|
| REF at SNV and MNV rows beside the 25 insertions | 110,017 | 154,545 | 155,329 |
| REF at SNV and MNV rows, the seven other places | 3,594,933 | 4,016,485 | 3,990,611 |
| ALT at both | 35,771 | 35,771 | 35,456 |
| Rows over 5% under the default path | 1,422 | 21 | - |
| REF at the 72 SNV rows the default path hands to the judge | 22,674 | 49,919 | (this is the default path) |
| Samples' own lists, 25,865 rows: rows whose REF moves; REF gained | - | 33; 532 | 0; 0 |

Of those 38 reads of the noisy samples the string check says REF for 25. The other 13 are ties by their bases, and the judge has a reason that the string check does not know:

- **2 reads need two insertions that slide over one stretch.** The judge never puts two such changes on one molecule (`Site::conflict`). The default path calls them REF too.
- **11 reads lie at one row whose only telling base is masked.** The listed insertion is a copy with one base changed. Other reads show that base as a change of its own, so the guard masks it, and REF then fits without the insertion.

**Scorings:** on the 243 pairs at most 19 for one of 334,256 reads (default path: at most 5), and 93% need one or two. On HG002, 81,935 reads asked: 93% need one or two, 99.9% at most 47, and three pass the stop of 400.

**Time and memory**

Against the branch without the rule: solo on this Mac (arm64), and on x86 (HPC, 2026-12-28, whole nodes, 4 threads, 4 repeats (`hg002_sv` 2), batches pf140 and pf141, 556 runs, 0 failures). x86 decides.

| | CPU, Mac | CPU, x86 | Bar of section 7 |
|:--|--:|--:|:--|
| The 24 joined pairs, in sum (Mac 87 s to 81 s, x86 137 s to 130 s) | **-7%** | **-5%** | held (3%) |
| The same, per place | -11% to +5% (4.8% at place 7, 9 rounds) | -9% to **+5.9%** (place 7, 5.4 s for 3 pairs; the others at most +0.8%) | over at place 7 on x86 (5%); accepted 2026-12-28 |
| The made-up 105-row cluster | 1.03 times (17.7 s, 18.3 s) | 1.03 times (30.2 s, 31.2 s) | held (1.4) |
| The speed kit's 29 arms, both read paths | -1% to +2.3% at the 9 arms of 5 s or more | not run whole | held (3%): no arm is over |
| HG002 `hg002_sv`, `hg002_tr`, `hg002_c246`, read judge | +2.3%, +1.4%, +2.1% | +1.0%, +1.5%, +2.9% | held (3%) |
| Production-like lists: 8 settings of IMPACT and ACCESS, 1,000 to 20,000 rows, up to 10 BAMs | part of the kit | read judge -0.7% to +1.5% (+0.7% in sum); default path -6% to +0.9% | held (3%) |

Place 7's excess on x86 is steady (5.7% to 6.3% in the four repeats) and about 0.1 s on a run of 2 s. The highest ratio to the C++ tool stays at 1.41 (ACCESS, 20,000 rows, one BAM: wall 0.997 of the build that ratio was measured on).

Memory (bar: 2 times): on the Mac at most 1.18 times today's at the 24 pairs (164 MB to 193 MB) and 1.12 times at the speed kit's arms; the largest arm, `hg002_sv`, stays at 3.4 GB. On x86 at most 1.21 times at the pairs and 1.04 times elsewhere but the cluster (83 MB to 100 MB).

**x86 counts as the Mac does:** 54 runs of the final build (the 24 pairs, HG002 `c246`, `tr`, `sv`, the cluster; both paths but for the last two) have 0 rows that differ. The Rust tests pass there: 666 in release, 665 in debug, clippy clean.

**The production-like lists** hold random positions, so listed rows lie near each other: the read judge moves REF at 37 of 147,000 rows (`partial_alt` at 4, depth at 1, ALT at none), the default path none.

**Planted faults:** 29 faults were put into the rule, its shortcut, the reach and the band one at a time. 24 fail a test. The other five change no call: steps 1 and 2 are shortcuts for what step 3 finds, the scoring that step 3 returns is a tie by itself where
REF does not win in it, and one guard only makes the shortcut step aside.
18 more were put into the exact shortcuts and the certificate's new uses. 14 fail a test. The other four change no answer: one names a band where the function takes none, one only scores more often, and two take away a guard for a first scoring
whose band hid a better path (0 of 642,600 made-up reads each).

**Seen, not this rule's:** where the reads carry an insertion that no row lists, reads of X's own molecule can count REF. It is older than this rule: at one made-up site 688 reads before it and 713 with it when the insertion is listed, 736 when it is not.
