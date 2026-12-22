# #335: the speed floor after phase 3 (HPC batch pf121)

Status: measured 2026-12-19 (§6); D1 (a) and D2 (a) decided 2026-12-19; D3 decided 2026-12-20 (the profile
pf123, measured 2026-12-20, §7); D4 decided 2026-12-20 (a, size the rest first; §8); D5 decided 2026-12-20 (a, the counter build; measured 2026-12-20, pf124, §9); D6 decided
2026-12-20 (a, D's plan first: `335-d.md`); D7 decided 2026-12-20 (a, count V; measured 2026-12-20, pf127, §11); D8 decided 2026-12-21 (a, V's scans made cheaper and counted again; measured 2026-12-21, pf128, §12; V's build plan `335-v.md`, 2026-12-21; V measured on HPC 2026-12-21, pf129, §13) · base develop 868c15eb (its engine is C1's
commit 409d3ef8, build `o335c1`) · measurement only: no code change, no count change · memory `speed-floor` ·
the batch it repeats: pf101 (`335-floor-pf101.md`)

## 1. Why

Phase 3's order (`335-phase3.md` §4, P1 (a), decided 2026-12-13) ends with "then the floor again (pf101's
kind)". Every phase 3 option is now in develop or stopped: E1 (#466), W+T (#468), A (#469), K1 (#470), K1c
(#471) and C1 (#473) are merged; K1b is stopped (`335-k1b.md` §9). pf106 to pf120 timed each option against
the build before it, with no C++ lines. So the judge's place against the floor after phase 3 is not known.
P3 (D, fewer state runs) is weighed only after this number (`335-phase3.md` §4).

The bound (memory `speed-floor`): faster than the C++ tool. Only where the judge is more accurate and cannot
reach the floor, its ratio to the C++ tool stays level as rows, BAMs and depth grow, at most 1.5 times in
every cell. Above 1.5, the cell goes to the operator, and accuracy is never cut. x86 (HPC) decides.

## 2. What runs

| role | what | build |
|---|---|---|
| C | the C++ GetBaseCountsMultiSample 1.2.5, run in place from the production folder (allowed 2026-10-30), with pf73's flags | the `cpp` line of `kit/run_prod.sbatch`, as pf101 |
| N | gbcms with develop's engine: the rules path and the judge (`--read-judge sequence`) | existing `o335c1` (409d3ef8) |
| O | gbcms at develop 6d280102, the end of phase 2 (pf101's N): the rules path and the judge (decision D1) | existing `dv6d28` |

- **No new build.** Both builds are READY on HPC (checked 2026-12-19). `o335c1` is the engine of develop
  868c15eb: `git diff 409d3ef8 868c15eb -- rust src pyproject.toml` is empty.
- **N and O must give the same MAFs.** Between them are only the seven phase 3 commits (E1, W+T, A, K1 and
  its test, K1c, C1). Each was exact on the 18-arm gate and on HPC's MAFs. This batch checks that once more,
  on the whole floor kit (§3).
- **Cells, data and settings** as pf101 ran them (`335-floor-pf101.md` §2 and §6): pf73's 8 DNA cells, 3
  repeats each; the order rotates by repeat (r1: C N O; r2: N O C; r3: O C N). pf101's work-folder BAM copies
  and PHI-free row lists, one warm read per task; no clinical BAM is read in place; no RNA cells. Both parts
  on `cmobic_short` with priority, `--time=02:59:00`, 4 CPUs, `--exclusive`, `--mem=0`,
  `--exclude=isco[001-011]`; at most 6 single-BAM tasks and 3 fill-out tasks at a time; job names
  `auto-gbcms-pf121.*`.
- **Size:** 24 tasks. pf101's 24 tasks ran in 35 minutes (the longest 17 min 26 s) with the slower `dv680` as
  O, so this batch is likely shorter.

## 3. What is measured and how it is read

- As pf101 §3: per cell and tool, the median wall time, CPU time and peak memory over 3 repeats. **The
  floor:** N judge / C and N rules / C, in each cell. **Level:** the N judge / C ratio as rows (1,000, 5,000,
  20,000) and BAMs (1 to 9 or 10) grow.
- **Phase 3's gain:** N / O for each path, wall and CPU, on the same node; per cell and as the sum of the
  cells' medians.
- **Output:** each run's exit code; each MAF has one data line for each input row. New against pf101: N's
  MAFs against O's, judge and rules, every data field (`cmp_maf.sbatch`, pf106's kind; only counts come
  back). Any difference stops the reading of the result and goes to the operator.
- Only aggregates come back (times, node names, counts). The MAFs stay on HPC.

**A guess, not a result.** The judge's own CPU is a judge run less the rules run in the same task (the
judge's time beyond the rules path). Phase 3's HPC ratios of it: E1 0.875 (pf106), W+T 0.935 (pf107), A 0.979
(pf111), K1 0.910 (pf113), K1c 0.956 (pf116), C1 0.997 (pf119). They multiply to about 0.69, a cut of about
31%. pf101 §6 put the cuts needed for 1.5 at 29% (IMPACT 20,000 × 1), 57% (ACCESS 20,000 × 1) and 23%
(ACCESS 5,000 × 9). If wall time follows CPU time, on pf101's walls:

| Data | Rows × BAMs | Judge / C++, pf101 | Guess after phase 3 |
|:--|:--|--:|--:|
| IMPACT | 20,000 × 1 | 2.02 | about 1.5 (at the line) |
| ACCESS | 5,000 × 1 | 1.29 | about 0.95 (near 1.0) |
| ACCESS | 20,000 × 1 | 3.25 | about 2.3 (above 1.5) |
| ACCESS | 5,000 × 9 | 1.88 | about 1.4 |

The other four cells stay under 1.0. The ratio still climbs with rows (ACCESS about 0.37, 0.95, 2.3), so
level is likely not met.

## 4. Decisions for the operator

**Decided 2026-12-19:** D1 (a), run O beside N with the MAF compare; D2 (a), 12 more repeats of C and N for
a cell within 0.05 of 1.0 or 1.5 (batch pf122). **Decided 2026-12-20:** D3, profile the current judge on
ACCESS 20,000 × 1 first, to size D before any build (batch pf123, §7). **Decided 2026-12-20:** D4 (a), size
the work D does not touch first, from pf123's tables and the code (no build, no HPC job).

- **D1: run O (`dv6d28`, the end of phase 2) beside N?** (a) Yes (recommended): phase 3's whole gain on the
  same nodes, and the MAF compare of N against O over the whole floor kit; about 1.5 to 2 times the node time
  of C and N alone. (b) No: C and N only; phase 3's gain then comes from pf101's numbers on other nodes and
  another day, and there is no compare.
- **D2: rerun near a line?** (a) Yes (recommended): as pf101's D2, a cell whose N judge / C or N rules / C is
  within 0.05 of 1.0 or 1.5 gets 12 more repeats of C and N (pf102's kind, batch pf122). The guess in §3
  puts two cells near a line. (b) No: 3 repeats only.
- **D3: the next step after the result** comes back to the operator with the table: P3 (D, fewer state
  runs; its readers need proofs first), a cell taken to the operator under the 1.5 bound, or another exact
  option from a new profile.
- **D4: the next step after pf123** (§7: D alone does not reach 1.5). (a) Size the work D does not touch
  first (recommended): the row's `Site` build, the allocator and the tag reads, from pf123's tables and the
  code; a plan page, no build and no HPC job; then D on top if the sum can reach 37%. (b) Plan D now: at most
  about 1.62 on this cell, high risk, 4 to 10 days. (c) Take the cell to the operator as it is (2.37, above
  1.5) and go on with #333.
- **D5: after the sizing of the rest** (§8: 1.5 only at nearly every ceiling). (a) One counter build on
  ACCESS 20,000 × 1 first (recommended): the counts behind D's and R2's reach (§8), a harness patch and one
  HPC job of pf110's kind; then a plan of builds with known reach. (b) Build R1 and R3 now (low risk, about
  8% at most), and D after its counts. (c) Take the cell to the operator as it is. **Decided 2026-12-20:** D5
  (a); HPC tests run wherever a figure is not known.
- **D6: after D5's counts** (§9: D reaches about 27% of the judge's run, 1.73 on this cell; with R1 and R3
  at their ceilings about 1.54; the exact options of §8 do not reach 1.5 even at their ceilings). (a) Plan D
  with an exact trigger, then R1 and R3, and take the measured ratio to the operator (recommended): the
  largest exact gain, and it cuts every cell; D's plan comes first (the proofs for its readers and the
  trigger; estimated 4 to 10 days, high risk). (b) Take ACCESS 20,000 × 1 to the operator now at 2.37 and go
  on with #333; D waits. (c) Build R1 and R3 first (low risk, about 8% at most), then D.
  **Decided 2026-12-20:** D6 (a); D's plan is `335-d.md`, then R1 and R3, then the measured ratio comes to
  the operator.
- **D7: the 1.5 bound on ACCESS 20,000 × 1** (§10; brought to the operator 2026-12-20). (a) Keep 1.5 and
  count V (§10) before any build: one counter build and one HPC batch (pf125's kind), D1 kept as V's first
  part (recommended). (b) Accept the cell above 1.5 at the measured ratio after D1, R1 and R3 (about 1.84),
  build those, go on with 6.8.0; V later. (c) Change where the bound applies (the production-shaped cells
  only, the 1-BAM 20,000-row cells kept as stress cells): a change to the rule, the operator's own.
  **Decided 2026-12-20:** D7 (a); 1.5 stays the bar on this cell; V is counted (its reader table, the scans'
  cost, the share settled) before D1 or V is built.
- **D8: after V's count** (§11: V is sound and settles 94.5% of bucket (0, −4) on this cell, 48.7% of the
  base, but its scans as built cost 35.7%; it nets 13.8% with D1 on the rest, no more than D1 alone, about
  1.85 with R1 and R3). (a) Make V's scans cheaper in the harness tree and count again (recommended): the
  step loop's band plans and D1's per-thread buffers in place of V's own, no band built for the check, the
  walks fused where they can be; one counter build and one HPC batch of pf127's kind; the target is 19.8 µs
  per strict scoring on this cell (now 33.5). Then V's build plan (D1 as its first part), R1 and R3, and the
  measured ratio. (b) Build D1, R1 and R3 now (about 1.84 on this cell); V later. (c) Change where the bound
  applies (as D7 (c)): the operator's own.
  **Decided 2026-12-21:** D8 (a); V's scans are made cheaper in the harness tree and counted again (pf128,
  pf127's kind) before V, D1, R1 or R3 is built; 1.5 stays the bar on this cell.
  **Measured 2026-12-21 (§12):** the scans take 10.3 µs per strict scoring on this cell (target 19.8); V with D1
  on the rest nets 38.9% of the base, a ratio of about 1.45, about 1.25 with R1 and R3 at their ceilings. The
  next step of D8 (a) is V's build plan (D1 as its first part), then R1 and R3, then the ratio measured.
  V's build plan is `335-v.md` (written 2026-12-21). **Decided 2026-12-21 (its B1):** V is built first; D1's
  skip in the step loop only if the measured ratio needs it; each build timed solo on every arm as well as on
  HPC. From the judge's whole CPU (412.6 s, pf121) the projection is about 1.47 to 1.53 with V and D1, so R1
  and R3 are needed for a margin; the level limit stays unmet by any exact option known (`335-v.md` §8).

## 5. Steps (each HPC command as in `docs/harness/measurement-harness.md`)

1. Read R1: the labels `pf121*` (and `pf122*` under D2) are free; `o335c1` and `dv6d28` are READY; the kit's
   `run_prod.sbatch`, `gather_times.sbatch`, `cmp_maf.sbatch`, `cmp_maf.py` and `noop.sbatch` equal the
   ledger's sha256; the C++ tool's path in `run_prod.sbatch` exists.
2. Make `kit/manifests/pf121.s` and `pf121.m` with `kit/local/make_pf121.py` (from `make_pf101.py`: N
   `o335c1`, O `dv6d28`; labels `pf121C`, `pf121RN`, `pf121JN`, `pf121RO`, `pf121JO`; no build job, so no
   `afterok`). Copy up; sha256 on both sides.
3. Submit `pf121.s` and `pf121.m`; then `gather_times.sbatch` and two `cmp_maf.sbatch` jobs (`pf121JO`
   against `pf121JN`, `pf121RO` against `pf121RN`), each `afterany` on both arrays; a `noop` job on all three,
   waited on with `sbatch --wait` in the background. Ledger rows with real times.
4. Copy back the `time_row`, `node` and `time_fail` files and the two compare tables only; aggregate with
   `kit/local/agg_pf121.py` (from `agg_pf101.py`, with N / O). Rerun under D2.
5. Write the result into §6 here, into `420-cycle-order.md` §1.4 (a column beside pf101), and into
   `CONTINUITY.md`.

The approvals this needs: the operator's yes to D1 and D2. The job kinds are approved: pf101's (2026-12-12;
pf73's 2026-11-13), the MAF compare (pf106, 2026-12-14) and the C++ tool in place (2026-10-30). The jobs read
only the work folder, apart from the C++ tool's own folder.

## 6. Result (pf121 and pf122, 2026-12-19)

Ran 15:43 to 16:08 (pf121, 24 tasks) and 16:10 to 16:16 (pf122, 24 tasks) on HPC; every run exit 0, every
cell 3 of 3 repeats (pf122: 12 more of two cells), every MAF one data line for each input row. Tables:
`hpc/out/pf121_agg.md` and `hpc/out/pf122agg/pf122_agg.md` (local, aggregates only); ledger rows 2026-12-19.

**N's MAFs equal O's.** The judge and the rules path, N (`o335c1`) against O (`dv6d28`): each 24 pairs, 75
files, 0 rows differing, 0 fields, 0 header differences, 0 missing. Phase 3 changed no count on the floor kit.

**The floor after phase 3** (median wall over the C++ tool's median wall; two cells pooled over 15 repeats):

| Data | Rows × BAMs | C++ s | Rules s | Judge s | **Judge / C++** | Rules / C++ | Judge / C++, pf101 | Band | Cut in judge less rules for 1.0 |
|:--|:--|--:|--:|--:|--:|--:|--:|:--|--:|
| IMPACT | 1,000 × 1 | 14.1 | 2.2 | 5.0 | **0.35** | 0.15 | 0.42 | meets | met |
| IMPACT | 5,000 × 1 | 30.4 | 5.6 | 19.2 | **0.63** | 0.18 | 0.84 | meets | met |
| IMPACT | 20,000 × 1 | 46.5 | 10.8 | 67.1 | **1.44** (15) | 0.23 | 2.02 | under 1.5 | 37% |
| IMPACT | 5,000 × 10 | 239.0 | 49.2 | 173.4 | **0.73** | 0.21 | 1.00 | meets | met |
| ACCESS | 1,000 × 1 | 19.1 | 2.9 | 8.4 | **0.44** | 0.15 | 0.47 | meets | met |
| ACCESS | 5,000 × 1 | 29.4 | 5.7 | 29.1 | **0.99** (15) | 0.19 | 1.29 | at the floor | met |
| ACCESS | 20,000 × 1 | 46.7 | 9.4 | 110.5 | **2.37** | 0.20 | 3.25 | above 1.5 | 63% (40% for 1.5) |
| ACCESS | 5,000 × 9 | 115.9 | 26.3 | 154.2 | **1.33** | 0.23 | 1.88 | under 1.5 | 30% |

- **D2 (pf122).** ACCESS 5,000 × 1: 0.990 over 15 repeats (paired median 1.009, range 0.921 to 1.067, 8
  above 1 and 7 below): at the floor, as IMPACT 5,000 × 10 was in pf102. IMPACT 20,000 × 1 (1.449 in pf121,
  0.051 from 1.5, added to the rerun because 1.5 is the bound D3 turns on): 1.442 over 15 repeats, all 15
  between 1.409 and 1.473, so under 1.5.
- **Level: not met.** The ratio still climbs with rows: IMPACT 0.35, 0.63, 1.44; ACCESS 0.44, 0.99, 2.37.
  With BAMs it rises less (IMPACT 5,000 × 1 to × 10: 0.63 to 0.73; ACCESS 0.99 to 1.33).
- **Against the bound:** 5 cells meet or are at the floor, 2 are under 1.5, and 1 is above 1.5 (ACCESS 20,000
  × 1, 2.37). That cell and the climb with rows go to the operator (D3). pf101 had 3 cells above 1.5.
- **Phase 3's gain** (N over O on the same nodes, over the sum of the cells' medians): the judge's wall 0.745,
  its CPU 0.741, the judge's own CPU (judge less rules) 0.701; per cell the judge's own CPU 0.68 to 0.71.
  §3's guess (0.69, the product of the six options' HPC ratios) held. The rules path did not move (1.004).
- **Memory:** the judge's peak is 0.06 to 0.35 of the C++ tool's.
- **What is left:** ACCESS 20,000 × 1 needs a 40% cut in the judge's time beyond the rules path to reach 1.5,
  and 63% to reach 1.0: about 37% and 58% of the judge's whole run there. D (P3, fewer state runs) was bounded
  at 16% to 29% of the judge's cycles on this cell before phase 3 (`335-phase3.md` §3, an upper bound). How
  much of today's run D would remove is not measured: phase 3 made each state run cheaper, so a profile of
  the current engine is needed to size it.

## 7. Result (pf123, 2026-12-20): the size of D

**D alone does not bring ACCESS 20,000 × 1 under 1.5.** Its ceiling is about 32% of the judge's run; 1.5
needs 37%. At the ceiling the cell is about 1.62.

Ran on HPC from 00:33, done by 00:38: build `c1lt` (the tarball of `o335c1` with line tables only), then the judge
and the rules path on ACCESS 20,000 × 1, 3 repeats, on Gold 6348 nodes (pf114's annotate and pf109's LBR call
graph). Every line exit 0; every MAF the same as pf121JN's r1 (6 of 6); perf 4.18.0, 0 lost samples. Under
perf the judge took 112.2 s (median), the rules path 10.3 s. Tables: `hpc/out/pf123_flat.md`, `pf123_cg.md`
and `pf123_ann.md` (local, aggregates only); ledger rows 2026-12-20.

**Where the judge's cycles go** (self cycles, % of the judge's whole run, median of 3 repeats):

| Part | % | Run once for each state? |
|:--|--:|:--|
| the fill (`run_from_avx2`, with its copies) | 52.5 | yes; S3c shares the first columns between a site's states |
| the band, copy check, edge reach and the scoring's own allocations (`Graph::reading` 6.29, `Lanes::scan` 4.95, `reached` 2.48, the rest 2.99) | 16.7 | yes |
| traceback (examined states only, after W+T) | 4.5 | for each examined state |
| everything else: the row's `Site` build (13.2% inclusive, a lower bound under LBR), other allocation, the tag reads (`placement_scores`, 2.4%), `read_view`, BAM decode, the rules-path work (6.8%) | 26.3 | no |

**D's ceiling.** An SNV site holds 4 states (REF, ALT and the two other bases; `decide.rs:2064`). D runs the
two other-base states only when a reader needs them.
- The fill: S3c makes about 2.5 full fills per read and row (`335-phase3.md` §2), so the first half of a
  fill is shared and each state runs the second half. The two other-base states hold 1.0 of the 2.5, which is
  40% of 52.5 = 21.0%.
- The rest of the scoring and the traceback: at most 2 of 4 states, 50% of 21.2 = 10.6%.
- The ceiling is 31.6% of the judge's run: the judge at about 75.6 s against the C++ tool's 46.7 s, **1.62**.
  The loosest case (no shared columns: 50% of all 73.7%) is 36.9% and 1.49. S3c's sharing is in the engine,
  so this case does not occur.
- Both assume that every row is an SNV and that no read needs the other-base states. Indel and MNV rows, and
  reads whose call reads the other bases (the readers in `335-phase3.md` §3), make the real gain smaller. An
  exact figure needs a counting build (how many reads and rows ask for the other-base states). That build
  ran as D5 (a); its counts are in §9 (D's reach about 27%).
- Before phase 3 the bound was 16% to 29%. Phase 3 made the other parts smaller, so the fill is now a
  larger share of the run (50.8% self, up from 38.75% in pf103).

**What D does not touch** is about 26% of the run. Its largest part is the row's `Site` build: 13.2%
inclusive, 7.4% in `build_core`. It is sized in §8 (D4 (a)).

## 8. The work D does not touch (D4 (a), 2026-12-20)

**The rest gives at most about 12% of the judge's run, and realistically about 5%.** D and the rest
together have a ceiling of about 40% against the 37% that 1.5 needs, so 1.5 is reached only if every option
gives nearly its ceiling. The real reach of the two largest options, D and R2, is not known without counts.

Sizes from pf123 (self cycles, % of the judge's whole run, median of 3 repeats; the code at develop 868c15eb):

| # | Part | % now | Exact option | Ceiling | Risk | What is not known |
|:--|:--|--:|:--|--:|:--|:--|
| R1 | the tag reads: YO, AS, XS (`placement_scores`, `shared/bam_utils.rs:511`) and NM (`read_view`, `decide.rs:1439`), each a scan of the aux block from its start; YO is mostly absent, so its scan reads the whole block | 2.6 | one pass reads the four tags (335-a.md §7); a tag is a pure function of the record, and the pass must follow htslib's rules for duplicate tags, damaged fields and strings | 2.0 (3 of 4 scans) | low to moderate | nothing |
| R2 | the respelling check in the `Site` build (`haplotypes.rs:2881`): for a row with an item that respells a candidate over a read, the site is built as `kept`, again without each item, then once more as the final site; the read-need test (`haplotypes.rs:1647`) scores the reads on `kept` and on each `without` (`call`, 4.9% inclusive) | 7.4 inclusive (`build_core`) | reuse `kept` as the final site where no item is left out (the same `Dropped`, so the same site); give the judge `kept`'s scores where its graphs and read are the same | 3.3 (one build of 2 + n, and half of `call`) | moderate to high | the rows that run the check, the items per row, how often the final site equals `kept`; overlaps D (`call`'s fills are in D's 52.5%) |
| R3 | the allocator: glibc's malloc and free | 7.3 (6.3 beyond the rules path) | a faster allocator (S1b's kind: mimalloc, 6% to 17% on the Mac in M; dropped for a crash at exit in 1 of about 3,500 runs, `335-exact-speedups.md`); or 335-a.md §7's held-out cuts (about 0.3% to 1.3% each, each changes a test expectation) | 6.3 (all of its time; a faster allocator removes only part of it) | low for values; the exit crash needs the 3,500-run test again | which allocator passes the exit test; memory may rise (S1b: +12% to 21%, inside the 2x allowance) |
| R4 | the read views per record per row (`read_view` without its tags, `decide.rs:1439`) | 2.4 | read once per record per bin | 0.9 (38% of reads repeat a record, pf110) | low | nothing: A1 was not built for this reason (335-a.md §5.1) |

Not options: the BAM reading and decoding (about 3.4%, the same in the rules path), the rules-path work
inside the judge run (6.8%), and the row's own bookkeeping (the judged and scored caches' hashes and
compares, the call's closures; each under 1%).

**Together** (% of the judge's run; the judge at today's 110.5 s against the C++ tool's 46.7 s):

| Set | Ceiling | Judge / C++ at the ceiling |
|:--|--:|--:|
| D alone | 31.6 | 1.62 |
| R1 to R4 alone | 12.5 | 2.07 |
| D, R1 and R3 (they overlap by under 1%) | 39.9 | 1.42 |
| D at two thirds of its ceiling, R1 and R3 at half | 25.2 | 1.77 |

The last line is a guess, given only to show the spread. A ceiling holds only where every row is an SNV and no
read asks for the other-base states (D), and where the allocator removes all of its own time (R3).

**What decides it:** the counts behind D's and R2's reach. The rule for a skip-type gain (memory
`speed-floor`, 2026-12-02) wants them before a build: the check's cost, the failed check's cost and every
exact reader. One counter build on ACCESS 20,000 × 1 (pf104's and pf110's kind, a harness patch, never
merged) can count:
1. the rows by type, and the states per row;
2. for each read and row, whether a reader of the other-base states (`335-phase3.md` §3) asks for one;
3. the rows that run the respelling check, their items, and how often the final site equals `kept`.

That build and its HPC job are D5 (§4).

## 9. Result (pf124, 2026-12-20): the reach of D and R2 (D5 (a))

**D reaches about 27% of the judge's run on ACCESS 20,000 × 1, not 32%: the cell at about 1.73. R2 reaches
under 0.5%.** With R1 and R3 at their ceilings the sum is about 35% (1.54); 1.5 needs 37%.

Ran on HPC from 12:32, done by 12:38: build `d5m` (C1 409d3ef8 + `d5m.patch` 06345f48: the counter only,
switched on by `GBCMS_JUDGE_D5_MEASURE=1`; a harness patch, never merged), then pf73's 8 DNA cells from
pf121JN's r1 lines, one repeat (pf124C), then the MAF compare against pf121JN: 25 files, 0 rows differ. Local
checks first: on the HG002 slices pri and tr the MAF rows are the same with the counter on and off; the
tree's pytest passes except the two contract tests that want `judge/d5m.rs` in the module map. Lines:
`hpc/out/pf124agg/d5_lines.tsv` (one per BAM), report `hpc/out/pf124_report.md` (local, aggregates only);
ledger rows 2026-12-20 12:32 to 12:54.

The counter counts, per run of a state's programme in `decided_over`, its cells (`band.cells` less the
cells before the column it starts at), by caller (the judge's scoring, the read-need test, the held-back
read's scores), by site (an SNV whose OTHER class is its two other bases alone, or not) and by state (an
other base or not). For each fresh scoring at such an SNV site it makes a second verdict with OTHER's best
left out (every counter still) and counts whether any field a count or a diagnostic reads differs.

**The counts on ACCESS 20,000 × 1** (all 8 cells in brackets where they differ):

| Count | Value |
|:--|--:|
| rows: SNV / INS / DEL | 18,066 / 987 / 947 (all cells: 90% SNV) |
| SNV sites whose OTHER class is the two other bases alone | 18,050 of 18,066 |
| fill cells in the other-base states | 37.5% (all cells 37.3%; §7 estimated 40%) |
| state runs / copy scans / tracebacks in the other-base states | 47.7% / 61.3% / 31.0% |
| band readings in the other-base states | 0% (they take another state's band) |
| scorings at those sites: fresh / from the cache of alike reads | 4,273,913 / 5,872,458 |
| fresh scorings whose verdict changes without the other-base states | 1,751 (0.04%): 1,419 of 12,022 OTHER calls, 332 of 452,278 depth calls, 0 of 3,809,613 ALT and REF calls (all cells: 14,428 of 21.0 million, 0.07%; ALT and REF never) |
| read-need test calls whose call changes without them | 265 of 238,120 (0.11%) |
| respelling check: rows / items / items the reads attest | 859 (4.3%) / 1,033 / 39 |
| rows whose final site equals `kept` | 25 of 859 |
| the read-need test's share of all cells | 8.2% (all cells 8.8%) |

**D's reach** (pf123's parts, % of the judge's run, times the other-base share above; an upper bound: it
assumes a trigger that runs the other-base states only for the reads whose verdict needs them):

| Part (pf123) | % of the run | Other-base share | D's reach |
|:--|--:|--:|--:|
| the fill | 52.45 | 37.5% of cells | 19.7 |
| copy scans (`Lanes::scan`) | 4.95 | 61.3% of scans | 3.0 |
| traceback | 4.54 | 31.0% | 1.4 |
| `reached` and the scoring's own rest | 5.47 | 47.7% of runs | 2.6 |
| band reading (`Graph::reading`) | 6.29 | 0% | 0 |
| **Total** | | | **26.7**: 81.0 s, **1.73** |

The reads that need the other-base states (0.04%) cost almost nothing. The open cost is the trigger: a
check that runs before the other-base states and fires at least for those reads. How often it fires and
what it costs are D's design. The counts point at one shape: the verdict changes only for OTHER and depth
calls, never for ALT or REF.

**R2's reach is under 0.5%.** The final site equals `kept` in 25 of 859 rows, so reusing `kept` saves about
25 of 21,892 builds. Where one item is left out, the final site is that item's `without` site: at least
about 650 rows (859 rows hold 1,033 items, so at least 685 hold one; not counted directly), about 0.2% of
the run. The read-need test's scores cannot go to the judge as they are: `call` keeps no paths or steps.

**Together** (ACCESS 20,000 × 1; today's 110.5 s against the C++ tool's 46.7 s):

| Set | Reach (% of the run) | Judge / C++ |
|:--|--:|--:|
| D (measured upper bound) | 26.7 | 1.73 |
| D, R1 and R3 at their ceilings | 35.0 | 1.54 |
| D and R1 to R4 at their ceilings | 36.1 | 1.51 |
| 1.5 needs | 37 | 1.50 |

The exact options of §8 do not bring this cell to 1.5, even at their ceilings. Under the bound (memory
`speed-floor`) the cell goes to the operator: D6 (§4). IMPACT 20,000 × 1 gives the same shares (37.0% of
cells; 0.11% of verdicts need the other bases).

**Harness notes.** `kit/run_prod.sbatch` removes the `GBCMS_*` variables before each engine run, but its
pattern stops at the first digit, so a counter switch passes only when its name has a digit (`D5`, `K1C`,
`A1`). New kit script `kit/count_lines.sbatch`: it copies the `NAME measure:` lines of run logs into one file
under `runs/`, so only those lines come back (a run log holds the command line).

## 10. The 1.5 bound against what is left (2026-12-20, from pf121, pf125 and pf126)

**The exact options measured so far stop at about 1.84 on ACCESS 20,000 × 1; 1.5 needs a 36.7% cut in the
judge's run.** D1 keeps 12.0% to 13.9% (`335-d.md` §7), R1 and R3 at most 8.3 points (§8): 22.2% in all.

**The ratio climbs with rows for a reason the cuts do not touch.** Wall time added per row, from 5,000 to
20,000 rows on one BAM (from 1,000 to 5,000 in brackets): the judge 5.43 ms (5.18) on ACCESS and 3.19 ms
(3.55) on IMPACT, steady; the C++ tool 1.15 ms (2.57) and 1.07 ms (4.07), falling as rows grow denser (it
reads each record once for every row it covers; the judge judges each read and row pair). Past 20,000 rows
the ratio tends to the ratio of these costs, about 4.7 on ACCESS and 3.0 on IMPACT. A cut of c in the
judge's run moves that limit to (1 − c) times it, so no exact option known keeps the ratio level on one
BAM's dense row lists (the "level" limit of memory `speed-floor`). The many-BAM cells are 0.73 and 1.33.

**One larger exact class is not yet sized: V, the verdict from scans.** In the floor cell, reads that fit
REF exactly and ALT with one difference (the bucket (0, −4)) are 78.9% of the strict scorings and take
181.4 s of the 393.0 s base in their four state runs (46.1%): the other bases 58.4 s (14.9%, D1's part)
and REF and ALT 123.0 s (31.3%). D1's scan already shows "no exact placement" in one pass. An exact scan of
REF (a placement found means REF scores 0) and of ALT (none found means ALT scores −4 or less) would settle
the verdict for these reads without any state run, if no reader needs more of REF or ALT than that: their
exact scores, ends, edge flags and paths have more readers than the other bases' scores (the margin, the
floor, `lost`, the traceback's readers; `335-phase2.md` §3.3 lists the comparison readers). With scans at
pf126's rates (about 6% of the base for the two), V's REF and ALT part nets at most about 25 points. 1.5
needs about 14.5 of them beyond D1, R1 and R3: V must settle REF and ALT for about 58% of these reads, the
share D1 reached for the other bases. V is the scan form of S3b's certificate (`335-phase2.md` §3.3), which
gives every state's exact score, end and path but costs what the fill costs (`335-g1.md` §5); the scan gives
less and costs a third of the fill.

**What a count of V needs** (the skip-type rule): the reader table of REF's and ALT's values with each
reader's need per read; the two scans' cost in the step loop; the share of bucket (0, −4) reads whose
readers the scans settle. D1's scan, proof (L1 to L5) and step-loop design carry over as V's first part.

## 11. Result (pf127, 2026-12-20): V's count (D7 (a))

**V is sound and settles 93% to 96% of the reads in bucket (0, −4), but its scans as built cost nearly three
quarters of what they save.** On ACCESS 20,000 × 1 it nets 12.9% of the judge's run (13.8% with D1 on the reads it
leaves), no more than D1 alone (12.0% to 13.9%). Counter build `d5t7` (C1 409d3ef8 + the harness patch d5t
v7, measurement only, never for merge), the 8 DNA cells; every MAF the same as pf121JN's (rows differing 0).

**What V does.** On every strict SNV scoring, before any state run, one bit-parallel walk over the read's
reach finds which of REF, ALT and the other bases hold an exact placement of the read's core. V settles the
scoring when all of these hold:

1. Exactly one of REF and ALT (the winner) holds an exact placement, and the other bases hold none.
2. The winner holds one exact path only, and that path lies in its narrow band (the band of step 0).
3. The other of the two (the loser) holds one path with at most one mismatch only, and no exact path of the
   core less a lead or a tail that holds one confident base (such a path also scores −4, a tie).
4. The read has no base outside its core (no low-quality or N base at an end), its core holds at least two
   confident bases, and the four graphs have one shape, one band plan and one reach.

Then the winner scores 0 and the loser −4 on the same nodes, and their kept values (rows, copy, reach,
steps) come from that one path; the other bases' best stays unset, as in D1's L5 (`335-d.md`). The readers
of the verdict take only these values of the examined states (`hap_on_path_in`, `alignment_on_path_in`,
`lying_copy`, `named_rows`); the halves go only to the trace line. The counter built the winner's and the
loser's values again on every settled read and compared them with the programme's.

| Cell | Strict scorings | Bucket, % of base | Settled, % of bucket | Saved, % of base | Scans, % of base | Scans, µs per scoring | Net | Net with D1 on the rest | Net with no set-up, D1 on the rest |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| ACCESS 1,000 × 1 | 208,855 | 48.3 | 95.5 | 46.2 | 30.5 | 28.1 | 15.6 | 16.3 | 25.2 |
| ACCESS 5,000 × 1 | 1,054,882 | 50.0 | 95.4 | 47.7 | 32.6 | 30.1 | 15.0 | 15.8 | 26.1 |
| ACCESS 5,000 × 9 | 5,738,043 | 49.2 | 95.6 | 47.0 | 32.2 | 29.4 | 14.8 | 15.5 | 25.8 |
| **ACCESS 20,000 × 1** | 4,273,913 | 51.5 | 94.5 | 48.7 | 35.7 | 33.5 | 12.9 | 13.8 | 26.2 |
| IMPACT 1,000 × 1 | 135,353 | 53.7 | 93.4 | 50.1 | 33.6 | 27.3 | 16.5 | 17.6 | 27.1 |
| IMPACT 5,000 × 1 | 699,671 | 54.2 | 93.3 | 50.6 | 33.9 | 27.7 | 16.7 | 17.9 | 27.6 |
| IMPACT 5,000 × 10 | 6,157,168 | 52.0 | 93.7 | 48.8 | 32.8 | 27.3 | 16.0 | 17.0 | 26.5 |
| IMPACT 20,000 × 1 | 2,772,369 | 54.3 | 93.2 | 50.6 | 34.8 | 28.9 | 15.8 | 17.0 | 27.6 |

**Sound on every cell.** In 15.4 million settled scorings: settled with other scores 0, winner's or loser's
values different from the programme's 0, settled outside the bucket 0. A local oracle test (80,000 random
graphs and reads, d5t v7) holds the same. It found two of the conditions above (the lead or tail with its
low-quality bases, a core of one confident base); the band condition is kept because the judge decides on a
band, not on the whole reach (it left 0 to 2 reads per cell here, 40 in HG002 `tr`).

**Where the reads V leaves are** (floor cell, % of the bucket): a base outside the core 2.2, a tie from a
lead or tail 2.1, the winner with more than one exact path 1.2, all others under 0.01.

**Where the scans' time goes** (floor cell, per strict scoring): set-up 11.7 µs (the masks of four graphs,
four band plans, new buffers); the first walk 8.0 µs (288 bases, three lanes); the loser's walk and the walks
back 9.2 µs (11.6 µs on the 79% that go on); the narrow band built for its check 3.8 µs; the rebuild 0.8 µs.
In all 33.5 µs, against 61.1 µs saved per settled read.

**What 1.5 needs.** With R1 and R3 at their ceilings (8.3 points), V with D1 on the rest must cut 28.4% of
the base: V's scans at most 84.5 s on this cell, 19.8 µs per strict scoring (now 33.5). Two parts are not
V's own work: the set-up above D1's 3.1 µs (the step loop makes the band plans already; D1 keeps its buffers
per thread) and the band built for the check (the step loop builds that band anyway; the check needs only
the path's diagonals). Without them the scans take about 21.1 µs: a cut of about 35.3% and a ratio of about
1.53. 1.5 then needs the walks about 7% faster, or a share of the reads V leaves (a base outside the core and
the ties are 1.1% of the base each).

## 12. Result (pf128, 2026-12-21): V's count again, its scans lean (D8 (a))

**V's scans now cost a third of what they did, with the same verdicts: on ACCESS 20,000 × 1, V with D1 on the
reads it leaves nets 38.9% of the judge's run, a ratio of about 1.45 (about 1.25 with R1 and R3 at their
ceilings).** The scans take 10.3 µs per strict scoring there (pf127 33.5; the target was 19.8). Counter build
`d5t8` (C1 409d3ef8 + the harness patch d5t v8, measurement only, never for merge), the 8 DNA cells; every
MAF the same as pf121JN's (rows differing 0). The ratios are projections from the counter build's shares of
the base; the measured ratio needs V built and timed (pf101's kind).

**What changed in the scans** (each is exact; a local test holds v8's verdict to v7's, field by field, on
80,000 random graphs and reads, and every cell settles the same scorings as pf127, 15,448,454 in all):

1. The four graphs' checks: the site's frame links (made once per site, as the step loop uses them) and the
   step loop's band check (`Kin::bands_alike`), in place of whole arrays compared on every read.
2. One band plan (REF's), and the walks' lanes in a buffer kept per thread.
3. The walks over the read's reach only (from its first base in reach to its last).
4. Before the first base where the four graphs differ, one lane for REF, ALT and the other bases (their
   bases agree there), with the loser's two lanes found in the same walk; the loser's own walk starts at that
   base.
5. The narrow band's check from the read's positions against the path's coordinates; no band is built.

| Cell | Settled, % of bucket | Saved, % of base | Scans, % of base | Scans, µs per scoring (pf127) | Net | Net with D1 on the rest (pf127) |
|:--|--:|--:|--:|--:|--:|--:|
| ACCESS 1,000 × 1 | 95.5 | 46.2 | 11.0 | 10.2 (28.1) | 35.2 | 35.9 (16.3) |
| ACCESS 5,000 × 1 | 95.4 | 47.7 | 11.0 | 10.1 (30.1) | 36.7 | 37.4 (15.8) |
| ACCESS 5,000 × 9 | 95.6 | 46.9 | 10.8 | 9.9 (29.4) | 36.1 | 36.8 (15.5) |
| **ACCESS 20,000 × 1** | 94.5 | 49.0 | 11.0 | 10.3 (33.5) | 38.1 | 38.9 (13.8) |
| IMPACT 1,000 × 1 | 93.4 | 50.3 | 12.7 | 10.5 (27.3) | 37.6 | 38.8 (17.6) |
| IMPACT 5,000 × 1 | 93.3 | 50.8 | 12.7 | 10.4 (27.7) | 38.1 | 39.3 (17.9) |
| IMPACT 5,000 × 10 | 93.7 | 48.9 | 12.2 | 10.2 (27.3) | 36.7 | 37.8 (17.0) |
| IMPACT 20,000 × 1 | 93.2 | 50.4 | 12.4 | 10.4 (28.9) | 38.0 | 39.2 (17.0) |

**Sound on every cell.** Settled with other scores 0, winner's or loser's values different from the
programme's 0, settled outside the bucket 0.

**Where the scans' time goes** (floor cell, per strict scoring): set-up 0.58 µs (pf127 11.7); the first walk
4.30 µs over 288 bases (8.0); the loser's walk and the walks back 4.48 µs (9.2; 5.68 µs on the 79% that go
on); the narrow band's check 0.18 µs (3.8); the rebuild 0.76 µs (0.8). In all 10.3 µs, against 61.8 µs saved
per settled read.

**What is left.** V's build plan (D8 (a)'s next step, `335-v.md`): V before any state runs, on D1's proof, with
the readers as in §11 and the tests that hold its verdict to the programme's; then R1 and R3; then the ratio
measured on x86. D1's skip in the step loop follows only if that ratio needs it (B1, decided 2026-12-21). The reads V leaves stay as in §11 (a base outside the core
2.2% of the bucket, a tie from a lead or tail 2.1%, more than one winner path 1.2%).

## 13. Result (pf129, 2026-12-21): V on HPC (Part A of `335-v.md`)

pf129 is pf116's kind of run. It compares develop's engine (`o335c1`) with V (`o335v1`, commit 0e8c8d57) on
pf111's 8 DNA cells. Each task runs the rules path, then the judge. There are 4 repeats with the order turned
round, on 4 CPUs, `--exclusive`. In all, 128 runs, 0 failures. Every MAF is the same: 32 pairs on each path,
0 rows differing. The bar is met.

**The judge's own CPU** (the judge run less the rules run in the same task), V over develop:

| Cell | Judge's own CPU | Whole judge run CPU |
|:--|--:|--:|
| IMPACT 1,000 × 1 | 0.665 | 0.796 |
| IMPACT 5,000 × 1 | 0.606 | 0.705 |
| IMPACT 20,000 × 1 | 0.611 | 0.666 |
| IMPACT 5,000 × 10 | 0.634 | 0.733 |
| ACCESS 1,000 × 1 | 0.653 | 0.766 |
| ACCESS 5,000 × 1 | 0.629 | 0.693 |
| **ACCESS 20,000 × 1** | 0.622 | **0.650** |
| ACCESS 5,000 × 9 | 0.633 | 0.689 |
| All cells | **0.627** (a cut of 37.3%) | |

The judge's own CPU is lower in 8 of 8 cells. The floor cell's whole judge run is 0.650 of develop's. The plan
expected 0.63 to 0.65 (`335-v-tasks.md`, Task 6), so the result is at the top of that range.

**The rules path:** the sum of the cells' medians is 1.002 of develop's. No cell of 5 s or more is above 1.03.
Peak memory is at most 1.155 of develop's (the limit is 2).

**The local solo timing** (2026-12-21, `plan670/perf/v1/time_v1b`; this Mac, 4 threads, each run alone, the
order turned round each repeat): V over develop, the median of the pair ratios. 0 failed runs. No arm of 5 s
or more is above 1.03 in CPU. Every MAF is the same (110 pairs).

| Arms | Path | Repeats | CPU, V over develop |
|:--|:--|--:|:--|
| Production-like, IMPACT and ACCESS, 1,000 to 20,000 rows | judge | 6 | 0.750 to 0.931 (IMPACT 20,000: 0.801; ACCESS 20,000: 0.750) |
| Production-like, IMPACT and ACCESS 20,000 | rules | 6 | 1.011 and 0.966 |
| Panel, ACCESS, WES and the HG002 sets | judge | 3 | 0.924 to 1.023; the arms of 5 s or more at most 1.001 |
| HG002 SV (1,513 s) | judge | 2 | 1.000 |
| The rules arms, RNA (a control) included | rules | 3 | 0.924 to 1.006 |

Peak memory is at most 1.130 of develop's (HG002 SV). One run started with one heavy process on the machine
after its 600 s wait (HG002 SV, V, repeat 1: 1.018 against its pair); the other repeat gives 0.981.

**Not measured yet:** the ratio against the C++ tool on x86 with V (the next step is R1 and R3, `335-v.md` §5,
then pf121's ratio again).

