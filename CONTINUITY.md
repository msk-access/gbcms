# CONTINUITY — where we left off

> Tactical state that must survive a closed laptop or a context summary.
> Update the **Now** and **Next** sections as work progresses. When a "Now" section is finished,
> move it to `.agents/archive/CONTINUITY_ARCHIVE.md` (older sections live there).

_Last updated: 2027-01-02_

## Resume here — the decisions before the judge becomes the default (2027-01-01)

#306, #335, #368, #369, #401, #405 and #406 are closed, and all the work so far is in develop at 680de8f5 (#488 to #494). Each open
decision is measured and shown on one visual page, one at a time.
- **#405 decided 2026-12-31:** under the judge a read off the position counts in DP whichever allele it shows (RJ-38;
  plan `docs/harness/plans/405-depth-rule.md`).
- **#401 decided 2027-01-01:** a tie with an unlisted allele is partial, and the share stays as it is (RJ-25; plan
  `docs/harness/plans/401-found-share.md`). The search for unlisted alleles goes in 6.8.0, before #331: measured, not
  built, and too slow on the hard public sets (section 9).
- **#306 decided 2027-01-01:** the line (3 fragments and 5%) stays sharp, and rows near it get no note (RJ-25; the same plan,
  section 10). Decided 2027-01-02: the line of 2 fragments for a wrong base that repeats stays at 2 (RJ-26); only the rules
  path uses it.

**Left for the next iteration** (each on the operator's word):
1. Three count decisions, in this order: #397 part 2 (a delins that replaces 50 REF bases or more: does a read that ends
   inside the event count?), #364 (a delins read that shows the other allele's base at a changed base: partial or not?),
   #410 (reads that carry a listed MNV and a listed insertion inside it: partial for both rows, or ALT?).
2. Two builds before #331: the search for unlisted alleles (#492: its five tests first, then speed, then the cause of one
   wrong base) and how nearness is counted (#493).
3. Then #332 (tests), #334 (acceptance), #336 (HPC gate) and #337 (the switch). RNA (#333) stays apart; it measures the
   decisions of #401 and #306 again.
4. The 30 old places that read a field by its name with a silent default (`OLD_PLACES` in
   `tests/test_field_reads_contract.py`; #490 blocks new ones): a clean-up in four commits, with no count change.

#401 and #306 left three questions, each measured first and decided on its own: a long deletion on few reads, a changed base
inside a deletion shorter than 50 bases, and the naming scan at a deletion past its window (#495).

## Before — #335: time and memory on joined lists (2026-12-30)

R3 (#479, 6e60f8d4) and the count rule of #406 (#487, 1d005dc8) are in develop since 2026-12-30, and #312 is closed.
Next is the step on time and memory (#335, #406 stays open for it): plan `docs/harness/plans/335-joined-memory.md`,
decided 2026-12-30. Part one (each different column kept once) is built on `feature/335-joined-memory`, reviewed, and
passed all six gates, x86 included (plan §9). Part two (one scoring for equal graphs) is not built: its trial is 2.45
times faster at the crowded place and 4 to 7% slower on ordinary lists on x86 (plan §6), so the joined list's time is a
known limit.
No comparison of allocators (decided 2026-12-30, `335-r3.md` §9). What led here:

R3 (the wait for the worker threads, and mimalloc 3.7.3 as the engine's allocator; plan
`docs/harness/plans/335-r3.md`) was built on `feature/335-r3` and passed gates 1 to 5 (§9): the judge's CPU on x86
0.966 of develop's over the 8 cells (lower in 8 of 8), the default path 1.011, 0 differences, 0 bad exits. mimalloc
stays although November's crash is not explained (R3-d, 2026-12-23). The ratio against the C++ tool is measured with it (pf137, 2026-12-23,
`335-v.md` §10): the judge is at 0.26 to 0.92 in 7 of 8 cells and at 1.41 in ACCESS 20,000 × 1, under 1.5; it still
climbs with rows (pf139, §11: 1.90 on ACCESS and 1.35 on IMPACT at 40,000 rows on one BAM). Decided 2026-12-24: the
bound is at most 1.5 in every cell of the kit, up to 20,000 rows on one BAM, which is met; the level limit is
withdrawn, and the climb past 20,000 rows is a known limit (`335-v.md` §8). #406 is
the last of Stage 3's four older tickets (`420-cycle-order.md` §3, Stage 3; #150 and #412 closed 2026-12-24, #312
2026-12-30): near a long listed insertion the judge's memory doubles with each nearby length change. Our own
data (2026-12-24) shows a larger problem with a joined list (many samples' rows over one BAM): where 25 insertions share
one place the judge takes 27 s a BAM against 0.4 s, passes the cap, and loses most REF reads at an SNV a listed
insertion copies. **Decided 2026-12-25** (plan `docs/harness/plans/406-joined-lists.md`): rule e says which reads count
REF beside a neighbour (an amendment of RJ-25, on both read paths); the cap stays at 64; time and memory get their own
step under #335 after it, with no count change; it ships in 6.8.0. The REF loss was
on the default path too, and is in 6.7.0, at the SNV rows it hands to the judge.

Phase 3's E1 (the edge flag in the fill, PR #466) and W+T (each traceback cell read once, only examined
states traced, PR #468) and A (scratch reuse in the judge and the region reader, PR #469; A1 dropped after
pf110) are in develop at 502e35ef. K1 (the AVX2 fill, PR #470) is in develop at 77f922f2, and its own
profile (pf114) is done (2026-12-16; "Now — #335", Left 2). K1c (the fill's best ends on lanes, PR #471) is
in develop at d0cc5de0 (2026-12-17, plan `335-k1c.md` §9). K1b (the insertion scan, plan `335-k1b.md`) is
stopped (2026-12-17, §9): the x86 compiler does not put its scan on lanes, and hand-written CPU-specific
instructions are not used; develop keeps the row loop. C1 (the copy check's bookkeeping, PR #473) is in
develop at 05a48d8d (2026-12-19, plan `335-c1.md` §7). #335's phase 2 options are all in develop since
6d280102 (PR #463, S3c, the last). The floor after them is measured (pf101 and pf102; plan
`docs/harness/plans/335-floor-pf101.md` §6): three cells are above 1.5, so D3 (the next step) is the
operator's. The next steps are "Left" in "Now — #335" below; each needs the operator's word first. The floor
after phase 3 is measured (pf121 and pf122, 2026-12-19; plan `docs/harness/plans/335-floor-pf121.md` §6):
phase 3's MAFs equal phase 2's; the judge over the C++ tool is 0.35 to 0.99 in 5 cells, 1.44 (IMPACT 20,000
× 1) and 1.33 (ACCESS 5,000 × 9) under 1.5, and 2.37 above it (ACCESS 20,000 × 1); still not level with rows.
Phase 3 cut the judge's own CPU to 0.701. D3 of that plan was decided 2026-12-20: profile first (pf123, §7).
D (P3, fewer state runs) has a ceiling of about 32% of the judge's run on ACCESS 20,000 × 1 (about 1.62); 1.5
needs 37%, so D alone does not reach it. D4 was decided 2026-12-20: size the rest first (§8). The rest (R1 one
tag pass, R2 the respelling check's builds, R3 the allocator, R4 views once) has a ceiling of about 12%; D with
R1 and R3 about 40% (1.42), so 1.5 needs nearly every ceiling. D5 was decided 2026-12-20: (a), one counter
build (d5m, run pf124 on the 8 DNA cells; §9): D reaches about 27% (1.73), R2 under 0.5%; with R1 and R3 at
their ceilings about 1.54, so the exact options do not reach 1.5 on this cell. D6 was decided 2026-12-20: (a), D's plan
with an exact trigger first (`docs/harness/plans/335-d.md`), then R1 and R3, then the measured ratio to the
operator. D's plan is written (2026-12-20): the trigger D1 (REF and ALT at 0 and −4, and one exact scan finds
no placement in either other-base graph) with its proof; the counter builds `d5t` and `d5t6` ran on HPC
(batches pf125 and pf126, the 8 DNA cells, every MAF the same): D1 is sound on every cell (0 violations, 0 verdicts
changed), D's ceiling measured directly is 20.8% of the floor cell's judge time, D1 in the step loop keeps
12.0% with the lean scan (about 13.9% with the scan held to the reach): a ratio of about 2.04, about 1.84 with
R1 and R3 at their ceilings (`335-d.md` §7). D7 decided 2026-12-20, (a): 1.5 stays the bar on that cell (`335-floor-pf121.md` §10: the ratio climbs with rows because the judge's cost per row is steady and the C++ tool's falls; a larger exact class V, the verdict from scans, is counted next: its reader table, the scans' cost, the share settled, before D1 or V is built). V counted 2026-12-20 (pf127, `335-floor-pf121.md` §11): sound on every cell, settles 94.5% of bucket (0, −4), 48.7% of the base on that cell, but its scans as built cost 35.7%, so it nets 13.8% with D1, no more than D1 alone; 1.5 needs the scans at 19.8 µs per strict scoring (now 33.5). D8 decided 2026-12-21, (a): V's scans made lean in the harness tree and counted again (pf128, `335-floor-pf121.md` §12): 10.3 µs per strict scoring, the same verdicts on every cell, V with D1 nets 38.9% on that cell (a ratio of about 1.45, about 1.25 with R1 and R3 at their ceilings, projected); next, V's build plan (D1 as its first part), then R1 and R3, then the ratio measured. V's build plan is written (2026-12-21, `docs/harness/plans/335-v.md`): Part A V before any state runs (proof V1 to V6 on D1's L1 to L5, the readers, the tests ported from d5t v8), with the 18-arm gate, solo timing on every local arm (RNA and production-like included) and pf116's HPC timing; then R1, R3 and pf121's ratio; Part B (D1's skip in the step loop) only if that ratio needs it (B1, decided 2026-12-21 after a review of the goal). The review: from the judge's whole CPU the floor cell projects to about 1.47 to 1.53 with V, so R1 and R3 are needed for a margin; the level limit stays unmet by any exact option known and goes to the operator with V's measured table. Part A's task plan: `docs/harness/plans/335-v-tasks.md` (2026-12-21; branch `feature/335-v` from develop 868c15eb, baseline clippy 0, cargo test 649, pytest 3,678). **Part A (V) is committed on `feature/335-v` (0e8c8d57, 2026-12-21; not pushed).** Its gates and HPC timing passed (pf129, `335-floor-pf121.md` §13): the 18-arm gate has 0 differences, every HPC MAF is the same, and the judge's own CPU is 0.627 of develop's (the floor cell's whole judge run 0.650). The local solo timing on every arm meets its bar (0 arms of 5 s or more over 1.03 in CPU; every MAF the same; `335-floor-pf121.md` §13). Follow-ups on the branch: the clippy 1.99 test fix and the results (6892979a); the release graph tests in the qa-check gate (90b0b6e7); the certificate, gate and shift-rule tests take each verdict with V on and with V off (decided 2026-12-21). V is in develop at 8ed0ba83 (2026-12-22, PR #475; `335-v.md` §9). R1, the four alignment tags read in one pass, is in develop at 2c16c2b6 (2026-12-23, PR #478; every gate passed, `335-r1.md` §7: the judge's own CPU on x86 is 0.974 of develop's, level on the Mac). R3, a faster allocator, has its plan page (2026-12-23, `docs/harness/plans/335-r3.md`; built the same day, above): the engine waits for its worker threads, then mimalloc 3.7.3, with the exit test first. R3's decisions are made (2026-12-23, its §8, (a) for each): mimalloc 3.7.3, merged no earlier than 2026-12-30; the wait for the workers stays in any case; the allocator is kept only if the judge run's CPU is at most 0.98 of develop's and lower in at least 6 of 8 cells. The ratio with V, R1 and R3 is measured (pf137, 2026-12-23, `335-v.md` §10; above). The level limit is withdrawn (2026-12-24, `335-v.md` §8). Next, on the operator's word: R3's merge (no earlier than 2026-12-30, after gate 6 on the head of PR #479). #333
(the RNA judge) resumes from `docs/harness/plans/333-rna-judge.md` §7, its last entry. Older resume notes
are in the archive.

## Now — #335, exact speed-ups (plans `335-exact-speedups.md`, `335-phase2.md`, `335-source-fixes.md`)

The rule (operator, 2026-11-14): speed is never bought with accuracy; a change is kept only if every output
field of every row is identical on every set, and the whole `--verbose` log too. Every change below met it
on the 18-arm gate (`batch680/gate335.py`), and on HPC 0 MAF rows differ in every compare.
- **Merged, stage 1:** S1, build settings (#439); S4, RNA and small items (#440, its fix #441). S1b
  (mimalloc 3.3.2) was dropped: 1 judge run in about 3,500 ended with a segmentation fault at exit. R3 brings
  mimalloc back as 3.7.3, with the wait for the workers (`335-r3.md`).
- **Merged, phase 2:** S2, shared scans (#443); S3a, the judge's small proved items (#444); source fix B,
  each copy of a read gets its own call (#452, RJ-37); S3b, the certificate in the read call (#457);
  source fix A, the sort-order check with the wide read (#458, its reopen test #460); S5, a narrower fetch
  per bin (#462); S3c, one band, one copy check and shared first columns per site (#463).
- **Merged, phase 3:** E1, the edge flag carried in the fill (#466, d5160d4a, 2026-12-14); W+T, each
  traceback cell read once and only examined states traced (#468, 77fa91ac, 2026-12-15); A, scratch reuse in
  the judge and the region reader (#469, 502e35ef, 2026-12-16); K1, the AVX2 fill (#470, 77f922f2,
  2026-12-16); K1c, the fill's best ends on lanes (#471, d0cc5de0, 2026-12-17); C1, the copy check's
  bookkeeping (#473, 05a48d8d, 2026-12-19); V, the verdict from scans (#475, 8ed0ba83, 2026-12-22); R1, the
  four alignment tags in one pass (#478, 2c16c2b6, 2026-12-23).
- **HPC timing on whole BAMs** (the plan's pf77 and pf78, run as pf97 and pf99, 2026-12-11). CPU, new over
  old, the sum of the cells' medians, rules path / judge path:
  - S2 over phase 2's base (develop 7e20e609): 0.677 / 0.905. S3a over S2: 0.992 / 0.889.
  - S3b over develop e8a62705: 1.003 / 0.992. S5 over develop 4ddb259e: 0.778 / 0.978.
  - S3c over develop ed36d77a: 1.003 / 0.866 (every judge cell 0.847 to 0.937).
  - Four cells read above 1.03 in 3 repeats (S3a: RNA 1,000 x 1; S3b: three rules cells). The reruns with
    12 more repeats (pf98, pf100) put all four at or below 1.023. Peak memory: no cell above 1.5 times
    phase 2's base (the highest 1.192).
- **The floor after phase 2** (pf101, 2026-12-13: pf73's 8 DNA cells, 3 repeats, the C++ tool 1.2.5 in
  place, develop 6d280102 and pf73's build on the same nodes; pf102: IMPACT 5,000 x 10 with 12 more
  repeats; plan `docs/harness/plans/335-floor-pf101.md` §6). The median wall over the C++ tool's:
  - the rules path 0.14 to 0.24 in every cell;
  - the judge meets it at IMPACT 1,000 x 1 (0.42), IMPACT 5,000 x 1 (0.84) and ACCESS 1,000 x 1 (0.47); 1.00
    at IMPACT 5,000 x 10 (15 repeats); 1.29 at ACCESS 5,000 x 1; above 1.5 in three cells: IMPACT
    20,000 x 1 2.02, ACCESS 20,000 x 1 3.25, ACCESS 5,000 x 9 1.88 (cuts of 29%, 57% and 23% in the
    judge's time beyond the rules path). Not level: the ratio still climbs with rows;
  - against pf73's build: the judge 0.608 of the wall time, the rules path 0.334.
- **Left:**
  1. D3 of the floor plan, decided (a) on 2026-12-13: profile the judge on ACCESS 20,000 x 1, then a plan
     page for the next exact option. The profile is done (pf103; the floor plan §7): the fill `run_from` 38.75%
     of the judge's cycles, the edge walk (`touches_edge` with `sources`) 23.8%, the allocator about 9.5%,
     the band, traceback and copy check 11.5%, aux-tag reads 2.3%. The plan page is
     `docs/harness/plans/335-phase3.md` (P1 to P3 decided 2026-12-13): E1 (the edge flag in the fill),
     K1 (a dispatched AVX2 fill), W+T (lighter sources, fewer tracebacks), A (fewer allocations, tags once).
     Added the same day: a hybrid by variant type, researched in `docs/harness/plans/335-hybrid.md`. At the
     tier plain SNV rows the judge and the rules path differ in 29% of rows (most by RJ-13's clipped reads;
     VAF moves by 0.01 or more in 0.36%); no truth set holds a differing row; no tool surveyed routes by
     type. The page's exact option G1 (a read's own diagonal scored without the fill, where the gap cost
     proves it optimal) is a phase-3 option. Its reach (a Python model, `335-phase3.md` "G1"): every state
     covered for 69.7% of read and row pairs in tier and 47.7% in across (87% to 93% at SNV rows); by the
     bar, a profile decides. The profile (pf104, build g1m: a counter only, MAFs equal to pf101's): G1's
     prediction held for 86% of step-0 states in ACCESS and IMPACT 20,000 x 1, holding 86% of the fill and
     edge time (an estimate of about 48% of the judge's cycles). At 0 the proof held; at -4 a design must
     close two gaps (a free route through another row's length-changing allele; the floor of 0 in
     repeats). The design is `docs/harness/plans/335-g1.md`, reviewed by an independent agent (revise:
     8 findings, all folded in); G-a to G-d decided 2026-12-13. The timing (G-a, local, 0 mismatches):
     on the panels G1 is slower once the gate and the traceback over the sets count (tier: G1b -9%,
     across -2%; HG002 +6% to +15%), so G1 stops as designed (`335-g1.md` §9). Next in phase 3: E1.
     The hybrid by type (H1, H2): rejected 2026-12-13 (`335-hybrid.md` §9). Its open question was
     measured in its own session (`rj13-clip-check`, merged into develop as PR #465, 22b29066; plan
     `docs/harness/plans/rj13-clip-check.md`): the clipped reads at SNV rows are real
     evidence (HG002 240 of 242 right, patients about 98%), so RJ-13 is kept as it is (option K, decided
     2026-12-13). REF to neither is the judge's margin of 4, not the clips. The matched-normal test stays
     listed as the way to settle the residual of about 1.7% (not scheduled). E1, the
     edge flag carried in the fill (`335-e1.md`): built in its own worktree (`feature/335-e1-edge-flag`,
     local only, 71197afb), exact against develop on 91 runs, but below the local (arm64) timing bar (§9:
     the judge's own CPU 1% lower on tier, 8.7% higher on across). The x86 profile on HPC (pf105, §10,
     2026-12-14) is exact and shows the opposite: the judge's own cycles 11.8% lower on ACCESS and 13.2%
     lower on IMPACT 20,000 x 1 (the walk's 23.8% gone, the fill 8.4 points dearer, no single hot line).
     E1 went on to §5.3 (E-d, decided 2026-12-14) and passed it: the 18-arm gate is exact (0 differences,
     every arm), and the HPC timing (pf106, §11) cuts the judge's own CPU 12.5% (every DNA cell 11.2% to
     13.4%; memory at most 1.039x). The arm64 loss is accepted as a platform effect (E-e, decided
     2026-12-14), and E1 is merged into develop as PR #466 (d5160d4a; no actionable bot comment). Its
     builds (`src_e1a`; HPC `e1lt`, `o335e1a`) are retired when #335 closes. W+T (`335-wt.md`), timed
     against d5160d4a: exact on the local check, the 18-arm gate and HPC (pf107: 128 runs, 0 differences on
     either path). The HPC timing (pf107, §9.8) puts the judge's own CPU at 0.935 of E1's (every cell 0.916
     to 0.949; peak memory at most 1.099x). One rules-path cell (IMPACT 5,000 x 1, 1.067) did not repeat in
     the confirmation (pf108, §9.9: 0.978 over 6 repeats), so W+T meets §5.3 (decided 2026-12-15). Merged
     into develop as PR #468 (77fa91ac; no actionable bot comment). Its builds (`src_wt`; HPC `o335wt`) are
     retired when #335 closes. Two double reads stay out of its scope (`335-wt.md` §8): the certificate's
     `edge_walk` and the linear aligner's `traceback_values`. Next in phase 3 (P1 (a)): A, timed against
     77fa91ac (started 2026-12-15 on `feature/335-a`). Its call-graph profile (pf109, `335-a.md` §1, exact):
     on ACCESS 20,000 x 1 the allocator 7.1%, copies 2.2% and aux-tag reads 2.3% of the judge run; the fill
     is SSE2 already (pf105). The plan page `335-a.md` (A1 to A8, reviewed: revise, folded in) was decided
     2026-12-15 (A-a to A-d, (a) each). A1 (tags once per record per bin) is not built: its counter run
     (pf110, §5.1) found too few reads that repeat a record (ACCESS 20,000 x 1 0.382, IMPACT 0.088; the go
     was 0.5 on both). A2 to A8 are committed locally on `feature/335-a` (08e17eca, not pushed): scratch
     reuse in the walk back and the step loop, the early stop, one decode buffer, the view keeping its
     vectors, one record read into in place; three new tests against develop's copies; the whole gate
     passed. Its checks (§5): exact locally against `src_wt` on all 544 runs (MAF, Parquet, VCF and DEBUG
     log lines; frozen copy `src_a`); the HPC timing pf111 (build `o335a`; `make_pf111.py`, `agg_pf111.py`)
     met the bar: the judge's own CPU 0.979 of W+T's over all cells (a 2.1% cut, lower in 8 of 8), no cell
     of 5 s or more above 1.03, peak at most 1.086, every MAF the same (252 files); the 18-arm gate
     (`batch680/gate335.py a --base wt`) passed with 0 differences on every arm, DNA and RNA. Merged into
     develop as PR #469 (502e35ef, 2026-12-16; no actionable bot comment). Its builds (`src_a`; HPC `o335a`)
     are K1's base, retired when #335 closes. Next in phase 3 (P1 (a)): K1, timed against 502e35ef.
  2. K, a SIMD fill (`335-phase2.md` §3.6): its estimate (about 2% after C) does not match the fill's 39%;
     it is K1 in phase 3, allowed under P2 as run-time dispatch (decided 2026-12-13). Started 2026-12-16 on
     `feature/335-k1` from 502e35ef (the operator's yes the same day); its plan page is `335-k1.md`. Its pricing
     (pf112, §2: the same source built whole for SSE4.1 and for AVX2 against A's build, every MAF the same) cuts
     the judge's own CPU by 5.6% (SSE4.1) and 9.3% (AVX2): by the rule fixed before it, K1 goes on and targets
     AVX2. An outside review (§9: revise) is folded in: release-mode tests on x86 CI, a counter that shows the
     wide copy ran, an `unsafe fn` entry behind one feature check. Decided 2026-12-16 (§8): K-a (a) build it for
     AVX2; K-b (b) the `docker-compare` judge run and the 18-arm gate's sets on HPC as x86 evidence; K-c (a) the
     insertion scan after K1's own profile. Built and measured 2026-12-16 (§10; 65102548, local, not pushed):
     pf113 met the bar (the judge's own CPU 0.910 of A's, lower in 8 of 8; no cell above 1.03; every MAF the same);
     the gate's sets on HPC with `--verbose` (g335h) and the 18-arm gate locally: 0 differences, data and logs;
     x86 tests all pass. Merged into develop as PR #470 (77f922f2, 2026-12-16; CI passed after a rerun of the
     two docker-test jobs that Docker Hub's pull limit stopped; CodeRabbit skipped a non-default base). K1's own
     profile (pf114, §11): the fill is 53.4% (ACCESS) and 53.7% (IMPACT) of the judge run; the insertion and the
     best ends are its two largest named parts, each about 9% of the fill (about 5% of the judge run). Decided
     2026-12-16 (K-d, §11): the best ends first (K1c), then the insertion scan (K1b), each its own change, timed
     against the build before it and kept only if it pays. K1c's plan page is `335-k1c.md` (reviewed, §8: revise, folded in); decided 2026-12-16: K1c-a (a) kept at 1% or more and 6 of 8 cells, K1c-b (b) the `--verbose` gate
     sets on HPC too, K1c-c (a) the block form; counted (pf115, §3.1): 11.4% of rows stay scalar (bar 0.5), so
     K1c is built. Built, measured and kept 2026-12-17 (§9, code 9e532d29): the judge's own CPU 4.4% lower than
     K1's (pf116, lower in 8 of 8 cells); exact on HPC's MAFs, the x86 `--verbose` sets (g335c) and the
     18-arm gate. Merged 2026-12-17 (PR #471, d0cc5de0). K1b's plan page is `335-k1b.md` (2026-12-17; reviewed,
     §8: revise, folded in): the insertion as a prefix maximum on blocks of 8 rows, timed against K1c's build
     (`o335k1c` on HPC, `plan670/src_k1c` here). K1b-a (a), K1b-b (b) and K1b-c (a) decided 2026-12-17 (§7). Counted
     2026-12-17 (§3.1, pf117): L 0.243, so K1b is built; the tail stays scalar. Built and exact, then stopped
     2026-12-17 (§9): in HPC's AVX2 copies the block's scan is scalar (`cmov`, no `ymm`), and no portable form gives a
     lane scan on x86; no timing was run. Decided 2026-12-17: no hand-written CPU-specific instructions without the
     operator (memory `speed-floor`); develop keeps the row loop. The code stays on the local branch only.
  3. C1, the copy check's bookkeeping (plan `335-c1.md`, 2026-12-17; from PR #463's review, `graph.rs`):
     `scan_after` and `scan` zero the band up front (S1, S4), and the `checked` reverse search (S2) and the
     `laid` walk (S3) grow with the square of a site's states (no fixed cap). In pf114 they cost under 0.5% of
     the judge run. No output change. Reviewed (§6: revise, folded in). Decided 2026-12-17 (§5): kept when exact
     and within the bar with no gain needed (C1-a (a)), all four spots (C1-b (a)), counts of examined entries as
     the worst-case evidence (C1-c (b)). Built and measured 2026-12-18 (§7, code 409d3ef8 on `feature/335-c1`):
     exact (the whole gate; the 18-arm gate, data and logs; HPC's MAFs and x86 tests); within the bar (pf119: one
     rules cell, impact 1,000 x 1, came back at 1.042 and ran again in pf120, 0.995 over 16 repeats); the judge's own
     CPU 0.997 of develop's; peak memory at most 1.05. Merged 2026-12-19 (PR #473, 05a48d8d; CI green, no
     actionable bot comment). Its builds (`src_c1`; HPC `o335c1`) are the next base, retired when #335 closes.
  4. An exit-time crash, once in 3,520 runs of S3c's merged gate (2026-12-11) and once in 3,520 of V's
     (2026-12-22): SIGSEGV in Python's shutdown, 0 frames in `gbcms._rs`; the likely thread is Rich's
     progress refresh thread (`pipeline.py`, `with Progress(...)`), which Rich does not wait for. The output
     was complete, and the rerun was identical. It is in the harness's "Known effects" with its evidence. A
     fix (gbcms redraws the bar from its own thread and waits for it) is merged (2026-12-22, PR #477,
     32ba0be1). S1b's fault at exit had the same rate; its cause is not known (three candidates, `335-r3.md`
     §2). R3's exit test ran on builds that have the fix: 0 bad exits in 20,000 plain runs on the Mac of develop's
     build, of 3.3.2 without the wait and of R3, and in 20,000 of R3 on x86 (`335-r3.md` §9).
  5. F1 (`335-phase2.md` §3.8): the long-deletion junction judge's scan reads past the one-row window
     (invariant 1, test geometry only), for its own ticket.
- **Harness:** the gate `batch680/gate335.py` (18 arms); the next base build is `plan670/src_r1`
  (the engine of develop 2c16c2b6; on HPC `o335r1`) until R3 merges, then `src_r3` (HPC `o335r3`). `src_c1`
  (HPC `o335c1`) was the ratio run's base (`335-v.md` §10). The S3c-era builds are retired (`REMOVED_BUILDS.md`). The HPC
  ledger: `~/test/gbcms/harness/hpc/LEDGER.md`.

## Now — 6.8.0 starts (tracker #420)

**6.7.0 is released (2026-11-10):** tag `6.7.0` on the merge 0f5c1f0b (#426); PyPI `gbcms 6.7.0`
(abi3 wheels for Linux x86_64 and Apple silicon, and the sdist); `ghcr.io/msk-access/gbcms:6.7.0`
(amd64 and arm64); the GitHub Release. #196 and the 6.7.0 milestone are closed. develop is at
6.8.0-dev.0. The 6.7.0 record (the gate, the decisions, the release) is in the archive.

**The theme (#420):** make the sequence read judge the default (#331), meticulously and
systematically. The operator decides the order at the start: count changes first, then speed and
structure once the counts settle. The judge meets the speed floor before it is the default (#335).

**First task — the judge's read-by-read check against 6.6.0** (the 6.7.0 release panel; CHANGELOG
6.7.0, "Release gate"). With `--read-judge sequence`, 456 rows flip against 6.6.0: 408 leave the
sign-out margin, 348 of them above the sign-out (138 DNP rows).
- Done: the DNP rows above the sign-out are a sensitivity gain, not a fault. The judge credits 1,544
  reads that 6.6.0 did not; 1,543 of them carry the DNP only in the soft clip, and 97% carry both ALT
  bases at Q20 or above (RJ-13: soft-clipped bases are the read's own).
- Done (2026-11-10 to 2026-11-12; harness notes `judge680/rbr/STATE.md`): the 58 SNV rows above
  the sign-out (57 agree with the judge, 1 ties); the 60 rows below it (37 SNV, 23 other). Merged:
  #430 (RJ-29: a realigner's placeholder tags are no evidence of the aligner's doubt), #432 (RJ-33
  and RJ-34 in the register), #433 (RJ-34: `TIED_WITH`, and the found alleles a listed row
  explains; ticket #431; plan `docs/harness/plans/tied-listed-reads.md`).
- Left, in this order: the judge faults at 2 places (equal REF and ALT scores where the bases
  differ; RJ-34's measure); the 152 rows above the sign-out that are not SNV or DNP (DEL 64,
  INS 53, MNP3-11 22, DELINS 13); the 48 rows the judge brings into the margin. Attribute each
  class read by read before any rule change (`.agents/rules/decision-protocol.md`).
- Acceptance rows for #331: the three shapes the rules count as 0 and the judge counts (6.7.0
  "Known issues": #417, the tandem duplication through #417, and #425).

**Harness (local, `~/test/gbcms/harness/plan670/`):**
- `gate_local/`: the release panel and its scripts (`judge_check.py`, `judge_verdicts.py`,
  `mnp_bases.py`, `strata3.py`, `class_map.py`, `class_split.py`, `zero_alt_*.py`,
  `run_judge670.sh`, which builds the judge arm).
- `m294/oracle_sibling_fast.py`: the oracle (BWA-MEM against REF, ALT and sibling haplotypes), with
  the arms `flip` and `flipj`.
- `r2/plain_trace.py` for traces (`docs/harness/measurement-harness.md`, "Traces").
- `gates/gate_wt.sh WORKTREE VENV LOGDIR`: the whole qa-check gate, one exit code per tool.
- `judge680/`: the tool survey for #417 and #425.
- `batch680/`: develop 44b02197's 18 arms over the tier, ACCESS, WES and HG002 (whole logs kept),
  and each later ticket's arms beside them (`README.md`; first reads in `READS.tsv`).
- `judge680/rbr/`: the read-by-read notes (`STATE.md`), labels and scripts; every patient-derived
  print goes through `./san`.
- Frozen builds: `src_<label>/.venv` holds an installed wheel (for example `src_v660` for 6.6.0 and
  `src_rc670d` for the candidate f7293618). `build_frozen.sh` makes them from checkouts in
  `frozen_src/`; the panel scripts at f7293618 are in `frozen_src/rc670d/`. `run_v660.sh` and
  `build_proto_*.sh` are finished one-off runs that still name the 6.7.0 session's scratchpad: do
  not rerun them as they are.
- The PHI rules hold: the patient files (for example `zero_alt_map.tsv`, `flips_judge.tsv`) stay
  local; never list a gate folder; take paths from the manifests inside a sanitized script.

**Plan-first:** the 6.7.0 trial did not meet its bar (`docs/harness/plan-first.md`, "Result").
Operator 2026-11-06: try it again on the 6.8.0 work, with a new bar fixed before the first
count-changing build.

**At the 6.8.0 release:** the app's auto-mode check stops an agent's push of a release tag (the push
publishes to PyPI and GHCR). The agent tags the merge commit locally and runs
`scripts/release.py check --tag X.Y.Z`; the operator pushes the tag; the agent then checks the
workflow, PyPI, GHCR and the Release page (release guide, steps 8 and 9).

**Open:** the guard's masks depend on `--min-baseq` (#374); the SNV tie rule with a confident third
base (#367); Nextflow resources wait for the sweep (branch `feature/nextflow-resources`, local).
#420's sub-issue list does not name #425 yet.

**Housekeeping (operator approval first):** 37 worktrees under `.claude/worktrees/` and
`../py-gbcms-d4`, most on merged branches: list them, and retire the merged ones to the Trash
(never `rm -rf`), then `git worktree prune`. The `release/6.7.0` branch on GitHub (deletion is
optional, release guide step 11).

## Next — 6.8.0 (tracker #420; the order decided 2026-11-12)

The plan page: `docs/harness/plans/420-cycle-order.md` (the measurements, the options, the stages).
- **Decided (operator, 2026-11-12: "Ok lets do meticulously"):** D1-A, the judge fault first;
  D2-B, measure and design speed now and build it after the counts settle; D3-B, DNA flips in
  6.8.0 and RNA stays on the rules path until #333 (6.9.0); D4-A, 6.8.0 keeps the path to the
  default (34 tickets, plus #364, #397, #401 and the fault ticket #435) and 24 tickets move to 6.9.0.
- **D3-B amended (operator, 2026-11-17: "R1 (a), R2 (c)"):** #333 is built in this cycle, RNA under the
  judge opt-in, its default decided at the freeze by DNA's bars; the speed work covers DNA and RNA
  (`335-phase2.md` §3.9). The ticket moves are drafted for the operator first.
- **Stage 0, housekeeping (posted 2026-11-13):** #429 closed; #425 added to #420; the milestone
  moves; #331's "done when" item 3 (RNA) moved with #333 under #328; the fault ticket #435. Open:
  Greptile's review credits (the operator) and the old-worktree script.
- **Stage 1, measurement only (started 2026-11-12):** the fault's mechanism (1.1); the 13 open
  rows of RJ-34's bar, then the 152 and the 48 (1.2); J1's 98 DNA failures sorted (1.3); speed
  sizing: a local HG002 profile, a survey, one HPC batch (1.4). Done: the survey (2026-11-12); the
  batch pf73 (2026-11-13; build dv680, develop 3be1765b): the judge at 0.76 to 5.27 of the C++
  time, the floor met only at 1,000 rows; at ACCESS 20,000 × 1 its extra time over the rules path
  must fall from 200 s to 3 s (plan page, 1.4). Open: the local HG002 profile; the scoring call's
  share of the judge on the 20,000-row cell (a profile of that cell).
- **Stage 2, the count decisions:** the fault fix (the trial's item 2); #405 (item 3); #401 with
  #306; the MNV and delins family (#410, #364, #414, #397); #418; the new classes; a baseline batch.
- **Stage 3, speed** (#335 with #150, #312, #412, #406). **Stage 4, the default** (J1 and J3 to
  J6: #332, #334 to #337; J2, RNA, is #333 in 6.9.0). **Stage 5, the release** (#318, the floor, the gate, the tag).
