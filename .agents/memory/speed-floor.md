---
name: speed-floor
description: "Speed floor: gbcms runs faster than the original C++ GetBaseCountsMultiSample, as a minimum; production-size benchmark before each release, for the default path. Speed is never bought with accuracy: only exact (count-neutral) speed-ups. Aim for fast always; only where the judge is more accurate and cannot meet the floor may it be slower: at most 1.5x the C++ tool in every cell of the kit, up to 20,000 rows on one BAM (2026-12-01, amended 2026-12-24); above 1.5x, discuss with the operator, never cut accuracy. A speed change makes no arm more than 3% slower in solo CPU on runs of 5 s or more, unless the operator accepts that arm by name (2026-12-02). Portable code only: no hand-written CPU-specific instructions (intrinsics, assembly) without the operator's decision (2026-12-17)."
metadata:
  type: project
---

gbcms must run faster than the original C++ GetBaseCountsMultiSample in general, as a minimum
(operator, 2026-10-30: "we should make sure that we are running faster then original C++
implementation in general as a minimum").

**Why:** gbcms replaces the C++ tool in MSK pipelines. A replacement that is slower costs every
pipeline run, whatever it gains in counts.

**Speed is never bought with accuracy** (operator, 2026-11-14: "we dont prioritze speed over
accuracy, we need to find solutions where speed is gained without loosing any accuracy"). A speed
gain must give the same output, every field, on every set. A cap, a sample, a skipped read or a
looser test that can change one read's call is not a speed option, not even as a fallback behind a
time bar. Where a decided rule costs time, the rule stays, and the work looks for exact speed-ups:
stop a count once its answer cannot change, compute a shared value once, skip work whose result
cannot reach the output. Show each one count-neutral (identical outputs on every set) before it
merges.

**Memory may rise to buy time, within a limit** (operator, 2026-11-16: "I am ok with memory
increase as long as we can reduce time and maintain accuracy", "Not unlimited increase", "I am ok
with 1.5 to 2x increase"). Report peak memory beside each timed cell, against the baseline before the
work began. Up to 2 times the baseline's peak is accepted when time falls and every output is
identical; name any cell above 1.5 times; above 2 times, bring it to the operator.

**Memory and time must not grow exponentially** (decided 2026-12-24) with the rows, the reads, the nearby changes or
an allele's length. The one known place that does, up to a stop at 64 copies, is the judge's mask copies beside a long
listed insertion (#406; the growth table is in `docs/harness/plans/420-cycle-order.md`, Stage 3).

**Accuracy may cost time, within a bound** (decided 2026-12-01, amended 2026-12-24). The aim is always the
floor: faster than the C++ tool. A path that gives the same counts must meet it. Only where the judge is
measurably more accurate and the floor cannot be reached, it may be slower: at most 1.5 times the C++ tool's
median wall time in every cell of the kit (up to 20,000 rows on one BAM, and 5,000 rows on 9 or 10 BAMs). A
cell above 1.5 goes to the operator to discuss. Accuracy stays the key: such a cell is never solved by giving
up accuracy. The more accurate rule stays, the work looks for exact speed-ups, and the operator decides on
the cell.

Until 2026-12-24 the ratio also had to be level (not climb with rows, BAMs and depth). That limit is
withdrawn, because no exact speed-up known meets it: the judge's cost for an added row is steady and the C++
tool's falls as the list gets denser. **The known limit, measured** (`docs/harness/plans/335-v.md` §10, §11):
every cell of the kit is at most 1.41, 7 of 8 are under 1; at 40,000 rows on one BAM the ratio is 1.90 on
ACCESS and 1.35 on IMPACT. It passes 1.5 near 24,000 rows on ACCESS and near 50,000 on IMPACT (projected).
The default path is at most 0.23 in every cell.

**A speed change makes no arm slower** (decided 2026-12-02). A speed change is kept only if no
harness arm is more than 3% slower in CPU time, measured solo (each run alone on the machine, warmed
venvs, medians of repeats in the order AB then BA), counting runs of 5 s or more; shorter runs are noise
(up to about 8%). An arm above 3% blocks the commit until the change is fixed, or until the operator
accepts that arm by name. Accepted so far: the default path on IMPACT 5,000 rows x 10 BAMs, 1.031 on x86
for #335's V, R1 and R3 together (2026-12-24); the 3% line stays for every other arm and for each later
change. Faster arms elsewhere do not offset a slower one. The arms include the
production-like arms (decided 2026-12-03; `docs/harness/measurement-harness.md`, "Rules for running"):
random positions with random ALT alleles at the production cells' row density, where a change that
gains on real calls can lose (#335's certificate: 0.90 to 1.00 locally, 1.09 to 1.19 on production).

**A skip-type gain is priced before the build** (decided 2026-12-02). A speed option that skips
work after a check (a certificate, a bound, an early stop) names three costs in its gain estimate,
and a counter build measures each one before the option is built: the check's own cost per item,
against the work it replaces; the cost when the check fails (the check, then the full work); and
every reader of the exact value that the option skips (a reader that needs the exact value makes
that item run). The share of work the check could skip is not a gain. This holds with or without
a plan page; `docs/harness/plan-first.md` (item 3) carries the same rule.

**How to apply:**
- Measure against the production C++ binary 1.2.5 on HPC, run in place from the production folder
  (allowed 2026-10-30; `kit/run_prod.sbatch`; no copy into the work folder is needed, and a batch without
  C++ lines left them out by its own design, not for want of the tool), on the same BAMs, variant
  list, reference, filters, counts and threads. Use production sizes, not
  the harness's small lists: the C++ tool spends about 8 s loading the reference, which hides the
  per-row cost on small lists. The kit is `kit/run_prod.sbatch` with `kit/manifests/pf71.*`
  (IMPACT and ACCESS, 1 BAM × 1k/5k/20k rows and a 9–10-BAM fillout, whole nodes, 3 repeats).
- Time a speed option on every data type its change reaches before it is kept or dropped: RNA with
  a GTF for an RNA or GTF change, mFSD for an mFSD change, a fill-out for a per-BAM change. A part
  that was not timed is never a reason to drop the option (operator, 2026-11-15: "No we should test
  on RNA as well so keep s4").
- Run that benchmark before each release, for whichever path is the default. Speed work goes to
  the path that is or will be the default; a speed-up only the outgoing path uses is out of scope
  (operator, 2026-10-31).
- Measured 2026-10-30 (develop fe34f443): the rules path meets the floor in all 8 cases (1.4–2.4×
  faster; ACCESS 1 BAM × 20,000 rows about equal); the sequence judge does not from 5,000 rows up
  (1.3–5.2× slower). The judge meets the floor before it becomes the default (6.8.0, #331; #335), or, where it is
  more accurate and the floor cannot be reached, at most 1.5x in every cell of the kit; above 1.5x, the
  operator decides (2026-12-01, amended 2026-12-24).
- Measured 2026-11-06 for the 6.7.0 release (pf72, develop f7293618, rules path only): met in all
  8 cases, rules wall over C++ 0.39–0.94; ACCESS 1 BAM × 20,000 rows still the closest (0.94).
- Report times with the rows (variants) and reads per data set, so a ratio such as "2× slower" has
  concrete numbers behind it.

**x86 decides where arm64 disagrees** (decided 2026-12-14, #335's E1). Local timings run on Apple arm64;
production runs on x86 (HPC). A change to the judge's fill moved in opposite directions: E1 was 8.7%
slower in the judge's own CPU on one local arm64 set (runs under 5 s) and 12.5% faster on every x86
production cell. The operator accepted the arm64 loss as a platform effect, and E1 merged (PR #466).
How to apply: for a fill-level change (K1 and the like), profile on x86 (`perf` on HPC) early, before a
local arm64 bar stops it; name any arm64 loss to the operator.

**Portable code only** (decided 2026-12-17, #335's K1b). Speed comes from less work, or from portable code that the
compiler puts on lanes in each CPU's copy, chosen at run time (K1's AVX2 copy of the fill, K1c's blocks). Hand-written
CPU-specific instructions (intrinsics, inline assembly, a hand-coded copy per instruction set) are not used without
the operator's decision. They add a copy of the logic that must stay exactly equal, run only on some CPUs (the local
gate on arm64 never runs an x86 copy), and their gain is timed on HPC's CPUs only.
How to apply: when a lane form does not go on lanes on x86 (read the line-table build's assembly at the block's lines),
the form is dropped and reported, not hand-coded. Bring an intrinsics option to the operator only with a measured gain
and a reason the portable forms cannot reach it.

Related: [[universal-haplotype-judge]], [[working-agreements]].
