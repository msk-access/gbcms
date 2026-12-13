# #335: the speed floor after phase 2 (HPC batch pf101)

Status: draft for the operator, 2026-12-12 · base develop 6d280102 (#335 phase 2 merged) · measurement only:
no code change, no count change · memory `speed-floor` · the batch it repeats: pf73 (`420-cycle-order.md` §1.4)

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
