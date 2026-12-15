# #335: the speed floor after phase 2 (HPC batch pf101)

Status: run 2026-12-12 and 2026-12-13 (pf101, and pf102 under D2; D1 and D2 decided (a), 2026-12-12); the
result is §6; D3 decided (a), 2026-12-13 · base develop 6d280102 (#335 phase 2 merged) · measurement only: no code change, no
count change · memory `speed-floor` · the batch it repeats: pf73 (`420-cycle-order.md` §1.4)

## 1. Why

The floor was last measured against the C++ tool on 2026-11-13 (pf73, develop 3be1765b). Since then, S1, S4
and every phase 2 option are in develop. pf97 and pf99 timed each option against the develop commit before it
and had no C++ lines. So the judge's place against the floor today is not known. K, the SIMD fill
(`335-phase2.md` §3.6), is decided from this number.

The bound (memory `speed-floor`): aim for faster than the C++ tool. Only where the judge is more accurate and
cannot reach the floor, its ratio to the C++ tool stays level as rows, BAMs and depth grow, at most 1.5 times
in every cell. Above 1.5, the cell goes to the operator, and accuracy is never cut.

## 2. What runs

| role | what | source |
|---|---|---|
| C | the C++ GetBaseCountsMultiSample 1.2.5, run in place from the production folder (allowed 2026-10-30), with pf73's flags | the `cpp` line of `kit/run_prod.sbatch`, as pf71 to pf73 |
| N | gbcms at develop 6d280102 (all of #335 phase 2): the rules path and the judge (`--read-judge sequence`) | new build `dv6d28` |
| O | gbcms at develop 3be1765b, pf73's build: the rules path and the judge (decision D1) | existing build `dv680` |

- N is a new build. Its Cargo.lock, Cargo.toml, build.rs and pyproject.toml are the same as 4ddb259e's, so it
  uses the crate set already on HPC (as pf99's builds did). The source goes up as a `git archive` of
  6d280102.
- **Cells:** pf73's 8 production DNA cells: IMPACT and ACCESS at 1,000 x 1, 5,000 x 1 and 20,000 x 1 BAM, and
  the fill-outs IMPACT 5,000 x 10 and ACCESS 5,000 x 9. Each cell runs 3 times. The build order rotates per
  repeat (r1: C N O; r2: N O C; r3: O C N), so a cold read falls on each build equally often.
- **Data:** pf73's BAM copies in the work folder and its PHI-free row lists, after one warm read per task (as
  pf97 and pf99). No clinical BAM is read in place. RNA is out: the floor kit has no RNA cells (pf72, pf73).
- **Settings:** as pf73. 4 CPUs for each tool, `--exclusive`, `--mem=0`, `--exclude=isco[001-011]`, job names
  `auto-gbcms-pf101.*`. Single-BAM cells: `cmobic_short` with priority, `--time=02:59:00`, at most 6 tasks
  at a time. Fill-outs: `cmobic_cpu`, `--time=06:00:00`, at most 3 at a time. The same filters, reference,
  variant lists and thread counts for C, N and O.
- **Size:** 24 tasks. pf73 took 0.5 to 6 minutes for a single-BAM task and 9 to 13 minutes for a fill-out
  task with one gbcms build. With O, a task takes about 1.5 to 2 times that. The cells of 5,000 rows or fewer
  are short, so decision D2 reruns any cell near a line.

## 3. What is measured and how it is read

- Per cell and tool: the median wall time (the floor's measure), CPU time and peak memory, over 3 repeats.
- **The floor:** N judge / C and N rules / C, the median wall over the median wall, in each cell.
- **Level:** the N judge / C ratio from 1,000 to 5,000 to 20,000 rows (IMPACT and ACCESS), and from 1 to 9
  or 10 BAMs. A ratio that climbs with rows is not level.
- **The cycle's gain (with O):** N / O for each path, wall and CPU, on the same node. pf97 and pf99 measured
  each step against the one before it; this gives the total since pf73 in one table.
- **Output:** each run's exit code, and each MAF has one data line for each input row. The rows of N, O and
  C are not compared: they count differently by design (RJ-36 and the other count decisions since 3be1765b;
  the C++ tool's own rules). The local 18-arm gate already showed that each #335 option changes no output.
- Only aggregates come back (times, node names, counts). The MAFs stay on HPC.

**A guess, not a result.** The judge-path CPU ratios of pf97 and pf99 multiply to about 0.68 (S2 0.905, S3a
0.889, S3b 0.992, S5 0.978, S3c 0.866). S1 gave 0.76 to 0.96 on the judge path (pf75). If wall time follows
CPU time, ACCESS 20,000 x 1 goes from 5.27 times the C++ time (pf73) to about 2.5 to 3.5 times. The
1,000-row cells stay under the floor. So the gap at the deep ACCESS and the fill-out cells is likely to stay
open, and above 1.5.

## 4. Decisions for the operator

- **D1: run O (pf73's build) beside N?** (a) Yes (recommended): the cycle's whole gain against the floor's
  last batch on the same nodes, for about 1.5 to 2 times the node time. (b) No: C and N only.
- **D2: rerun near a line?** (a) Yes (recommended): a cell whose N judge / C or N rules / C is within 0.05 of
  1.0 or 1.5 gets 12 more repeats of C and N, as pf98 and pf100 did (one repeat of a short run moved up to
  18%). (b) No: 3 repeats only.
- **D3: the next step after the result.** It comes back to the operator with the table: K (§3.6 of
  `335-phase2.md`), a further exact option, or a cell taken to the operator under the 1.5 bound.

## 5. Steps (each HPC command as in `docs/harness/measurement-harness.md`)

1. Read R1: the labels `dv6d28` and `pf101*` are free; `dv680` is READY; the C++ tool's path in
   `kit/run_prod.sbatch` exists.
2. Copy up the source of 6d280102, `kit/manifests/pf101.s` and `pf101.m`. `kit/local/make_pf101.py` makes
   them from `make_pf73.py` (the `cpp` line and pf73's cells) and `make_pf99.py` (several builds in one task,
   the order rotated). Build `dv6d28`.
3. Submit `pf101.s` and `pf101.m` after the build. Write the ledger rows with real times.
4. Copy back the `time_row`, `node` and `time_fail` files only; aggregate with `kit/local/agg_pf101.py`
   (from `agg_pf73.py`). Rerun under D2.
5. Write the result into `420-cycle-order.md` §1.4 (a new column beside pf71 and pf73) and into
   `CONTINUITY.md`.

The approvals this needs: the operator's yes to this plan. The C++ tool in place is allowed (2026-10-30), and
the job reads only the work folder. It is the same kind of job as pf73, approved on 2026-11-13.

## 6. Result (2026-12-13)

pf101 ran 24 tasks from 22:37 to 23:12 on 2026-12-12; every run exited 0, and every cell has 3 good repeats of
each tool. Each MAF has one data line for each input row, for every tool. Two changes from §2 and §5:
- `dv680` was no longer on HPC. It was rebuilt under the same label from the same staged inputs (develop
  3be1765b, the same pins and crate set). O reproduces pf73: judge / C++ 0.79 to 5.47 (pf73: 0.76 to 5.27),
  rules / C++ 0.40 to 0.93 (pf73: 0.39 to 0.94).
- The fill-outs ran on `cmobic_short` with priority, `--time=02:59:00`, 3 at a time, as the manifests set, not
  on `cmobic_cpu` for 6 hours. The longest fill-out task took 17 min 26 s.

**The floor** (the median wall over the C++ tool's median wall, 3 repeats; pf102: 15 repeats):

| Data | Rows × BAMs | C++ s | Rules s | Judge s | **Judge / C++** | Rules / C++ | Judge / C++, pf73 | Cut in the judge's extra time for 1.5 | for 1.0 |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| IMPACT | 1,000 × 1 | 14.2 | 2.2 | 6.0 | **0.42** | 0.15 | 0.76 | met | met |
| IMPACT | 5,000 × 1 | 29.8 | 5.5 | 25.1 | **0.84** | 0.19 | 1.36 | met | met |
| IMPACT | 20,000 × 1 | 46.4 | 10.9 | 93.9 | **2.02** | 0.23 | 2.98 | 29% | 57% |
| IMPACT | 5,000 × 10 | 231.4 | 49.9 | 231.3 | **1.00** | 0.21 | 1.64 | met | at the line |
| ACCESS | 1,000 × 1 | 19.7 | 2.8 | 9.3 | **0.47** | 0.14 | 0.80 | met | met |
| ACCESS | 5,000 × 1 | 29.7 | 5.6 | 38.3 | **1.29** | 0.19 | 2.33 | met | 26% |
| ACCESS | 20,000 × 1 | 46.5 | 9.2 | 150.8 | **3.25** | 0.20 | 5.27 | 57% | 74% |
| ACCESS | 5,000 × 9 | 111.2 | 26.5 | 209.5 | **1.88** | 0.24 | 2.96 | 23% | 54% |

- **The rules path** meets the floor in every cell, at 0.14 to 0.24 of the C++ time.
- **The judge** meets it in 3 cells and is at the line in IMPACT 5,000 × 10. D2 reran that cell (0.99 in 3
  repeats) with 12 more repeats of C++ and the judge (pf102): 1.00 over 15 repeats (the paired ratios 0.97 to
  1.03, 7 above 1 and 8 below). ACCESS 5,000 × 1 is under 1.5. Three cells are above 1.5: IMPACT
  20,000 × 1 (2.02), ACCESS 20,000 × 1 (3.25) and ACCESS 5,000 × 9 (1.88).
- **Level: not met.** The judge's ratio still climbs with rows: IMPACT 0.42, 0.84, 2.02; ACCESS 0.47, 1.29,
  3.25. It climbs a little with BAMs: IMPACT 5,000 rows 0.84 to 1.00 (1 to 10 BAMs); ACCESS 1.29 to 1.88 (1 to
  9 BAMs).
- **The cycle's gain** (the new build over pf73's, on the same nodes, the sum of the cells' medians): the
  judge 0.608 of the wall time and 0.615 of the CPU time (cells 0.54 to 0.68); the rules path 0.334 and
  0.328 (cells 0.21 to 0.43). §3's guess (judge about 0.68 times S1's 0.76 to 0.96; ACCESS 20,000 × 1 at
  2.5 to 3.5) holds.
- **Memory:** the judge's peak is 0.06 to 0.32 of the C++ tool's.

Worked example, ACCESS 20,000 × 1: C++ 46.5 s, the rules path 9.2 s, the judge 150.8 s. The judge's time
beyond the rules path is 141.6 s. At 1.5 times the C++ time it may be 60.6 s, a cut of 57%; at the floor,
37.3 s, a cut of 74%. From 1,000 to 20,000 rows the judge's extra time grows by 7.1 ms for each added row on
ACCESS and 4.2 ms on IMPACT (pf73: 10 and 5.6 ms), while the C++ tool's whole time grows by 1.4 and 1.7 ms.

**D3 (the operator's call; three cells are above 1.5). Decided (a), 2026-12-13:** profile the judge on ACCESS
20,000 × 1 (pf103, pf91's job kind), then a plan page for the next exact option.
- (a) Profile the judge on ACCESS 20,000 × 1 on HPC, untraced except for the profiler, to find where its
  time goes after phase 2; then a plan page for the next exact option from that profile. Recommended: the
  three cells need cuts of 23% to 57%, and the options left on file do not reach that.
- (b) K, the SIMD fill (`335-phase2.md` §3.6): about 2% of the judge's time after C. It cannot close the
  gap alone.
- (c) Discuss the three cells as they are, under the 1.5 bound. Accuracy is not cut.

Files (local, aggregates only): `harness/hpc/out/pf101_agg.md`, `pf101_time.tsv`, `pf102_agg.md`; the scripts
`kit/local/make_pf101.py`, `agg_pf101.py`, `make_pf102.py`, `agg_pf102.py`; the ledger rows of 2026-12-12
22:26 to 2026-12-13 09:29.

## 7. The profile under D3 (a) (pf103, 2026-12-13)

pf91's job kind (`kit/run_prof.sbatch`: `perf record -F 999 -N`, a flat profile of self time per function, no
call graph), on ACCESS 20,000 × 1, build `dv6d28`, the judge and the rules path, 3 repeats on one node each
(09:56 to 09:59). Every MAF is the same as pf101's (6 of 6). Under perf the judge took 151.9 s of wall time and
563.5 s of CPU; the rules path 10.2 s and 30.4 s. The judge's cycles are 20.5 times the rules path's, so its
time beyond the rules path is 95% of its total.

| Share of the judge's cycles | Function (self time) | What it is |
|--:|:--|:--|
| 38.75% | `graph::run_from` | the column fill of the read against a state's graph |
| 14.74% | `graph::sources` | a cell's sources, read back for the edge walk and the traceback |
| 9.04% | `graph::touches_edge` | the edge walk: from the best ends back through every tying source |
| 9.5% | libc `malloc`, `free`, `realloc`, `memmove` and the like | memory allocation (the rules path: 0.9%) |
| 4.51% | `Graph::reading` | the band of a read on a graph |
| 3.67% | `graph::traceback` | the traceback of the best path |
| 3.32% | `Lane::scan` | the copy check (S3c) |
| 2.28% | `bam_aux_next`, `bam_aux_get` | aux-tag reads (the rules path: 0.00%) |
| 1.45% | `Graph::reached` | |

The rest of the judge is under 1% a function. Against pf91 (2026-12-04, develop 0f17cfd5, before S3b, S5 and
S3c; the same cell): the fill was 38.6% and the edge walk with its sources 19.3% of a total 18% larger, so
both kept about their cost in seconds through phase 2. Two facts for the next plan:
- The fill is 39% of the judge's cycles. K's estimate in `335-phase2.md` §3 (about 2% after C) does not
  match this profile.
- The edge walk (`touches_edge` with `sources`) is 24%, more than half of the fill's own cost.

The next options and their decisions are in `335-phase3.md`.
