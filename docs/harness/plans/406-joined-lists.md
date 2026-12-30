# #406: the read judge on joined lists (REF reads, the cap, time and memory)

Status: decided 2026-12-25, build started. Every option below was
measured on copies that are never merged (`harness/r3/builds/cap*`: the engine of `o335r3` plus switches).
New conditions: 1 · HPC batches: 0

**Decided 2026-12-25**

1. **Which reads count REF: rule e** (section 3), an amendment of RJ-25. A listed or found neighbour can explain a change that a read shows. It no longer holds back a read that REF fits as well as any
   allele, unless another allele ties REF with no neighbour, or beats REF beside some set of neighbours. The rule holds on both read paths. Joined lists may be more than 3% slower for it (measured: 2% over 24 pairs,
   32% at the made-up 105-row cluster). This holds for joined lists only; every other arm keeps the 3% bar.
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

1. If another allele ties REF on a path with no neighbour, the tie stays.
2. Score the read with no neighbour. If REF fits as well as the best score did, and wins, the read is **REF**.
3. Otherwise take the neighbours on REF's best path, and drop each one REF does not need. If REF does not win beside the rest, the tie stays.
4. Look for a set of neighbours beside which another allele beats REF. Start with all neighbours; take the ones on the rival's best path; compare REF and the rival beside exactly
   those; then leave out each of them in turn and repeat, while a rival still fits as well as the best score did. If one set speaks for a rival, the tie stays.
5. Otherwise the read is **REF**.

**The search in step 4 has a hard stop.** In theory the sets double. So it stops after 400 sets, the tie stays (today's result), and a debug line says so. On our
data it is far from that: at most 53 sets for one read beside 25 insertions, at most 8 at the other places (59 pairs).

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
5. **The bound:** a test with 25 insertions at one place asserts that no read tries more than 400 sets.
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
