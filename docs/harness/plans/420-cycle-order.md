# #420: the order of the 6.8.0 work

Status: decided 2026-11-12 (operator: "Ok lets do meticulously"): D1-A, D2-B, D3-B, D4-A, with
D3-B applied to D4's lists (section 2, "Decided"). Stage 1 started the same day. Sources: the tracker (#420)
and the 45 open tickets on its path, read with every comment on 2026-11-12; `CONTINUITY.md`; the
harness notes. Measured on 2026-11-12: the test suite under the judge (section 1.3) and the RJ-34
bar's rows after #433 (section 1.2). Measured on 2026-11-13: the judge's speed at production
sizes (the HPC batch pf73, section 1.4). Measured on 2026-12-13: the same after #335 phase 2 (pf101,
section 1.4). Measured on 2026-12-19: the same after #335 phase 3 (pf121 and pf122, section 1.4). Patient rows
appear as counts and shapes only.

## 1. Where 6.8.0 stands

### 1.1 Done since 6.8.0 started

#430 (RJ-29: a realigner's placeholder tags are no evidence of the aligner's doubt; the first item
of the plan-first trial), #432 (RJ-33 and RJ-34 in the register), #433 (the held-back reads named:
`TIED_WITH`, and the found alleles a listed row explains), #434 (the docs after the merge).

### 1.2 The bar for the default (RJ-34), after #433

RJ-34: every signed-out row that 6.6.0 counts within the sign-out's margin and the judge counts
below it is either named (A) or has a cause on the fix list or a decision behind it (B). 37 rows
were in that group on 2026-11-11 (the 6.6.0 tier, 13,323 signed-out DNA rows).

| Group | Rows | With a name after #433 | Left |
|:--|--:|--:|:--|
| A: the reads carry another allele | 17 | 15 | 2: one row with no allele named (`ZERO_ALT`, `PARTIAL_DOMINANT` only); one unlisted 70>1 delins under the naming floor (#273) |
| B1: ties with a listed neighbour | 3 | 3 (`TIED_WITH`, n 28 to 68) | 0 |
| B2: judge faults (equal REF and ALT scores where the bases differ; 2 places) | 4 | 0 (one row names a found allele; all four carry `UNEXPLAINED_READS`) | 4: a fix |
| B3: 5 reads or fewer | 2 | 2 (`TIED_WITH`, n 22 and 33) | 0 |
| C: not yet read | 11 | the 3 checked carry `UNEXPLAINED_READS` only | 11: read them |

20 of the 37 rows carry a name. The fault and the 11 unread rows are the work left on this bar.

**After Stage 1.2 (2026-11-12; the 11 unread rows and the 2 unnamed A rows read by hand by an
Opus agent, every print through the sanitizer; counts and shapes only):**

| Group | Rows | Change | Left |
|:--|--:|:--|:--|
| A: the reads carry another allele | 24 | +6 SNV rows under a listed delins over the site (#398, decided in 6.7.0; named by `OBSERVED_ALLELE` and `TIED_WITH`); +1 ACCESS INS3 whose moved reads tie a found DEL1 that 54% of the reads write (named in part: `COEXISTING_ALLELE` names the DEL1, not these reads; the flags: [QC Flags](../../reference/qc-flags.md)) | 2 unnamed: a DEL6 with substitutions in cis, scanned at 4.8% against the 5% floor (#306); the 70>1 delins the scan's window cuts short (#273, #306) |
| B1: ties with a listed neighbour | 4 | +1 MNV2 whose first base is under Q20 (decided 2026-11-02) | 0 |
| B2: judge faults | 5 | +1 SNV at the second place (3 of its 7 moved reads are the listed INS2 row's) | 5: the fix (Stage 2.1) |
| B3: 5 reads or fewer | 3 | +1 SNV (4 reads) | 0 |
| B4: an open ticket | 1 | new: an SNV where a third-base state ties ALT for 10 reads from a dense mutation cluster (#367, the tie rule with a confident third base) | 1: #367 joins the path to the default |

The ACCESS INS3 row is the plan's open question: a tie with a found allele is not named by
`TIED_WITH` (partial or depth).

**The judge fault's mechanism (Stage 1.1, 2026-11-12; an Opus agent on made-up sequence, then
a trace build on the real run):** at the first place (two SNVs, a found 1,086-base deletion 10
bases on), `needed_by` (`judge/haplotypes.rs:1565`) asks whether the reads need the found
deletion as context of only the first 400 reads that reach it, in coordinate order
(`ATTEST_MAX_READS`; every reaching read since RJ-35, 2026-11-14), and keeps it only where 2 reads and 5% of them need it. The reads that
need it are its carriers with a short piece before the junction; they start last, so none is
weighed, the deletion is dropped, and every state ties for them. On the real run, with no cap
the judge gives 6.6.0's counts (201 and 250 ALT, against 148 and 206 with the cap); no other of
the run's 434 rows changes. On made-up sequence it fires for a found deletion of about 30 bp or
more with its junction within about half a read after X. The second place (a listed INS2 and
DEL2; 3 rows) has another trigger: on reads with many differences, REF's path skips a short
piece of the read and ties ALT. It is a separate scorer question.

### 1.3 The gate for the default (#331)

| Item | State | Number |
|:--|:--|:--|
| J1, tests under the judge (#332) | not started | 201 failures on develop 3be1765b (147 in the 6.7.0 round; that list is not kept, so the rise is not attributed). 103 are the judge refusing RNA. 98 are DNA tests in 22 files: the read-judgment spec cases 29, the masked-repeat contract 15, the long-deletion contract 10, the locus-alleles and complex-exact contracts 8 each. Neither binning-invariance failure breaks the invariant: one compares the rules path's routing, which a judge-only suite cannot do; the other is an RNA refusal. |
| J2, RNA under the judge (#333) | not started; the judge refuses RNA | the tier has 33 RNA runs of 411 |
| J3, acceptance (#334) | not started | the batch arms for `--min-baseq` 0, 10, 30 exist (batch680) |
| J4, speed (#335) | measured 2026-10-30, 2026-11-13 (pf73), 2026-12-13 (pf101, after #335 phase 2), 2026-12-19 (pf121, after phase 3) and 2026-12-23 (pf137, with V, R1 and R3) | pf137: met in 7 of 8 cells, 1.41 in the last (ACCESS 20,000 × 1); not level (pf139, 2026-12-24: 1.90 on ACCESS and 1.35 on IMPACT at 40,000 rows), a known limit (decided 2026-12-24, `335-v.md` §8, §11); the bound of 1.5 is met in every cell; table in 1.4 |
| J5, HPC gate (#336) | not started | |
| J6, switch-over (#337) | not started | 14 TEMPORARY judge switches to remove; `--rescue-homopolymer` to remove (#261) |
| Before #331 | #401 and #306 (a found allele's share and its line), #405 (DP for off-anchor reads) | decided 2026-12-31 and 2027-01-01 (section 3, rows 2.2 and 2.3); left to build: #492 (the search for unlisted alleles) and #493 (how nearness is counted); three questions they left: #495 |
| Decide with the default | #397 part 2, #364, #410 (the MNV and delins family), #418 (a stopgap to remove) | measured in part; #414 and #406 are closed |
| Acceptance rows (the judge already counts them right) | #417, #425, #290, #276, #293 | close at the flip |

### 1.3a J1's 98 DNA failures, sorted (Stage 1.3, 2026-11-12)

Sorted by a Sonnet agent from the test texts, the failure reasons and the register; no test was
edited. Checked: the 98 are exactly the 201 failures less the 103 RNA refusals.

| Group | Tests | What it is | What it needs |
|:--|--:|:--|:--|
| R, the judge breaks a decided rule | 3 | One gap: the judge has no candidate for a read's own indel beside the site (RJ-7, RJ-8, RJ-20) | a red test, then the fix |
| P, the expectation encodes the rules path | 19 | A homopolymer fixture where REF ties ALT one unit along (4); RJ-34's naming (2); decided by design on 2026-10-28/29 (3); VNTR and duplication fixtures (8); another allele is partial (2) | 3 operator notices, by group |
| H, harness | 23 | Spliced reads, for J2 (7); rules-path warnings and traces (6); strict xfails the judge now fixes (5); two FASTAs beside a BAM (2); 3 others | no expectation change |
| U, no decided rule settles it | 53 | U-W: a read that does not hold the whole window, counted by one confident telling base (23); U-S: a read that spells another complete allele, partial or neither (12); U-E: one confident mismatch inside the ALT event (7); U-F: another allele on 2 fragments inside the event (4); U-run: a run of changes from the window's last base (5); U-N: a listed neighbour beside a deletion (2, #297) | six decisions |

Check on U-F: RJ-26 says that a substitution inside the event on 2 or more fragments and 5% is
another allele; RJ-25's floor of 3 fragments is for alleles nobody listed. So U-F may be an R
case. It is read again when J1 is worked (Stage 4.1).

### 1.4 Speed (the floor: faster than the C++ GetBaseCountsMultiSample 1.2.5)

Amended 2026-12-01 and 2026-12-24: the aim stays faster than the C++ tool. Only where the judge is measurably
more accurate and cannot reach that, it may be slower: at most 1.5 times the C++ tool's median wall time in every
cell of the kit (up to 20,000 rows on one BAM, and 5,000 rows on 9 or 10 BAMs). A cell above 1.5 goes to the
operator, and is never solved by giving up accuracy. The limit that the ratio must not climb with rows, BAMs or
depth is withdrawn (2026-12-24, `335-v.md` §8 and §11); the climb past 20,000 rows is a known limit, with its
numbers in memory `speed-floor`.

Measured on HPC with the pf71 kit's production tasks (whole nodes, untraced, 3 repeats, the
median wall time): on 2026-10-30 (pf71, develop fe34f443) and on 2026-11-13 (pf73, develop
3be1765b, build dv680). The rules path met the floor in all 8 cells both times (0.39 to 0.94 of
the C++ time). The judge met it only at 1,000 rows:

| Data | Rows × BAMs | Judge / C++, pf71 | Judge / C++, pf73 | **Judge / C++, pf101** | **Judge / C++, pf121** | Rules / C++, pf73 | **Rules / C++, pf101** | **Rules / C++, pf121** | C++ s | Rules s | Judge s | Judge less rules, s | C++ less rules, s | Cut needed in judge less rules |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| IMPACT | 1,000 × 1 | 0.75 | 0.76 | **0.42** | **0.35** | 0.42 | **0.15** | **0.15** | 14.6 | 6.1 | 11.1 | 5.0 | 8.5 | met |
| IMPACT | 5,000 × 1 | 1.31 | 1.36 | **0.84** | **0.63** | 0.46 | **0.19** | **0.18** | 29.9 | 13.8 | 40.7 | 26.9 | 16.0 | 40% |
| IMPACT | 20,000 × 1 | 2.84 | 2.98 | **2.02** | **1.44** | 0.55 | **0.23** | **0.23** | 46.1 | 25.3 | 137.5 | 112.2 | 20.8 | 81% |
| IMPACT | 5,000 × 10 | 1.63 | 1.64 | **1.00** | **0.73** | 0.58 | **0.21** | **0.21** | 235.7 | 135.8 | 386.3 | 250.4 | 99.8 | 60% |
| ACCESS | 1,000 × 1 | 0.82 | 0.80 | **0.47** | **0.44** | 0.39 | **0.14** | **0.15** | 21.2 | 8.3 | 17.0 | 8.7 | 12.9 | met |
| ACCESS | 5,000 × 1 | 2.06 | 2.33 | **1.29** | **0.99** | 0.62 | **0.19** | **0.19** | 30.3 | 18.9 | 70.6 | 51.6 | 11.4 | 78% |
| ACCESS | 20,000 × 1 | 5.15 | 5.27 | **3.25** | **2.37** | 0.94 | **0.20** | **0.20** | 46.2 | 43.2 | 243.2 | 200.0 | 3.0 | 98% |
| ACCESS | 5,000 × 9 | 2.85 | 2.96 | **1.88** | **1.33** | 0.75 | **0.24** | **0.23** | 117.2 | 88.2 | 346.9 | 258.6 | 29.0 | 89% |

The seconds and the cuts are pf73's. pf101's seconds and cuts are in `335-floor-pf101.md` §6, pf121's in
`335-floor-pf121.md` §6.

**After #335 phase 2 (pf101, 2026-12-13, develop 6d280102, build dv6d28; pf73's tasks, C++ and pf73's build
on the same nodes; plan `335-floor-pf101.md`):** the rules path is at 0.14 to 0.24 of the C++ time. The
judge meets the floor in 3 cells and is at the line in IMPACT 5,000 × 10 (1.00 over 15 repeats, pf102).
ACCESS 5,000 × 1 is under 1.5 (1.29). Three cells are above 1.5 and go to the operator: IMPACT 20,000 × 1
(2.02), ACCESS 20,000 × 1 (3.25) and ACCESS 5,000 × 9 (1.88); they need cuts of 29%, 57% and 23% in the
judge's time beyond the rules path. The ratio still climbs with rows, so it is not level. Against pf73's
build on the same nodes, the judge takes 0.608 of the wall time and the rules path 0.334.

**After #335 phase 3 (pf121 and pf122, 2026-12-19, develop 868c15eb, build o335c1; pf101's tasks, C++ and
phase 2's build dv6d28 on the same nodes; plan `335-floor-pf121.md` §6):** the MAFs of both builds are the same
(judge and rules, 0 rows differing). The judge meets the floor in 4 cells and is at the line in ACCESS 5,000
× 1 (0.99 over 15 repeats). IMPACT 20,000 × 1 (1.44 over 15 repeats, all under 1.5) and ACCESS 5,000 × 9
(1.33) are under 1.5. One cell is above 1.5 and goes to the operator: ACCESS 20,000 × 1 (2.37); it needs a
40% cut in the judge's time beyond the rules path for 1.5 and 63% for 1.0. The ratio still climbs with rows,
so it is not level. Against phase 2's build on the same nodes, the judge takes 0.745 of the wall time and
its own CPU (judge less rules) 0.701; the rules path did not move.

**With V, R1 and R3 (pf137, 2026-12-23, the engine of PR #479, build o335r3; pf121's tasks, C++ and o335c1 on the
same nodes; `335-v.md` §10):** the MAFs of both builds are the same. The judge meets the floor in 7 cells: IMPACT
0.26, 0.45 and 0.92 at 1,000, 5,000 and 20,000 rows, 0.51 at 5,000 × 10; ACCESS 0.27, 0.65 at 1,000 and 5,000 rows,
0.84 at 5,000 × 9. ACCESS 20,000 × 1 is at 1.41, under 1.5. The rules path is at 0.14 to 0.23. The ratio still climbs
with rows, so it is not level: at 40,000 rows on one BAM it is 1.90 on ACCESS and 1.35 on IMPACT (pf139, 2026-12-24,
`335-v.md` §11). The judge's cost for an added row is steady and the C++ tool's falls. The rules path is level
from 20,000 rows up (0.19 and 0.23).

"Judge less rules" is the time the judge takes beyond the rules path on the same task. "C++ less
rules" is the most it may take and still meet the floor, if the work both paths share (the
fetch, the pile-up, the output) stays at the rules path's time. The judge's peak memory is 0.12
to 0.32 of C++'s.

Worked example, ACCESS 1 BAM × 20,000 rows (pf73): C++ 46.2 s, the rules path 43.2 s, the judge
243.2 s. The judge must become 5.3 times faster to meet the floor there: its extra 200.0 s must
fall to 3.0 s, a cut of 98%. The extra grows faster than the rows. From 1,000 to 20,000 rows it
goes from 8.7 s to 200.0 s on ACCESS (about 10 ms for each added row) and from 5.0 s to 112.2 s
on IMPACT (about 5.6 ms), while C++ grows by 25.0 s and 31.5 s.

The levers measured so far give tens of percent, not 5 times: one cache slice per row (#150)
saves about 10% of the judge's CPU; per-variant read slicing (#312) saves 14% on an HG002 arm; the
SNV rows routed to the judge (#412) cost 2.25 and 2.81 times the rules path on two HG002 arms.
The judge changed after 2026-10-30 (the fit rule, the background, `TIED_WITH`); from pf71 to pf73
its ratio moved by -0.02 to +0.27. C++, the same program in both batches, moved by -4% to +18%
between pf72 and pf73 on the same tasks (node to node), so moves of this size are not attributed.

**Speed sizing, first results (Stage 1.4, 2026-11-12):**
- The survey (Fable; `speed_survey.md`, local): the options that cannot change a count by
  construction (one cache slice per row, one backward walk, a SIMD kernel, one read view per bin,
  shared site work, reused bands, build flags) give together about 2 to 2.9 times (an estimate:
  the gains overlap). 5 times needs a fast path for reads that spell a state exactly, whose ties,
  paths and ends must first be proved the same. Its basis: the HPC profile of 2026-10-31 on
  #150 (the read call 71.3% of the judge's CPU, the site build 10.9%, the shared work 14.8%).
- The judge's scoring time by read class, from the traced batch680 judge arm (44b02197; the
  `judge fits` line's `ns=`; traced and 10 jobs at a time, so only the shares are read; the clock
  covers the scoring call, not the whole read call):

  | Set | Reads under 2 µs (cache) | Best score 0 (exact) | Other scored reads |
  |:--|--:|--:|--:|
  | ACCESS (across, 155 runs) | 36.5% of reads, 0.4% of the time | 57.9%, 88.9% | 5.6%, 10.6% |
  | IMPACT (tier, 80 runs) | 42.3%, 0.7% | 49.0%, 73.7% | 8.7%, 25.7% |
  | HG002 (7 sets) | 0.5%, 0.0% | 73.6%, 63.5% | 25.9%, 36.5% |

  An exact read costs about 160 µs on ACCESS (89 µs on IMPACT): the whole programme over every
  state for a read whose best score is 0. On ACCESS the reads that are not exact hold 10.6% of
  the scoring time, under the survey's 15% line, so an exact-read fast path could carry the gap
  there if its results are proved identical. Not yet measured: the scoring call's share of the
  whole judge on the 20,000-row production cell. pf73 ran untraced, so it gives the whole time
  (the table above) and not that share; a profile of that cell gives it.
- The HPC batch pf73 (2026-11-13): the table above. 24 tasks, each with C++, the rules path and
  the judge; every run exited 0.
- The local HG002 timing did not run: the load average stayed between 6 and 16 for 2 h 40 min,
  above the agent's limit of 3.

### 1.5 The milestone

58 open tickets in 6.8.0. #364, #397 and #401 are under #331 but have no milestone. 36 of the 58
are on the path to the default (D4; #429 among them, to close now); 22 are not.

## 2. Decisions for the operator

### D1. What comes first in the count work

- **A (recommended): the judge fault first,** on a new ticket. At two SNVs 9 bases apart, 6.6.0
  counts 201 and 250 ALT reads (the sign-out 202 and 250); the judge counts 148 and 206. A found
  1,086-base deletion 10 bases on (184 reads) is the only extra item: its context ties the reads
  that hold its junction with at most 40 bases before it, with equal scores on every state (-43 to
  -55), so the site is never weighed. With the background switch off, the judge gives 6.6.0's
  counts there. The mechanism inside the scorer is not found. A scorer fault can move reads in any
  class, so class measurements made before its fix may have to be done again.
- **B: the "before #331" decisions first** (#405, #401), the fault after.

### D2. Speed: when to measure and design

- **A: as decided on 2026-10-31,** speed after the count work. Risk: the gap is 5.2 times at the
  worst case and the known levers give tens of percent. A design that needs a change of
  structure, found late, moves the release.
- **B (recommended): measure and design now, build after the counts settle.** One HPC batch (the
  pf71 kit, untraced, whole nodes) on develop 3be1765b; a local profile on HG002 (public data); a
  survey of options by a Fable agent. No speed code until the counts settle, so no count moves.
- **C: decide after B's numbers** whether the flip waits for the floor.

### D3. RNA in 6.8.0

- **A: the judge counts RNA in 6.8.0.** Build #333 (the judge on a spliced reference) with #409,
  #293 and #178. Not started. No measurement of the judge on RNA exists; 103 of J1's 201 failures
  are its refusal.
- **B (recommended): DNA flips in 6.8.0; RNA stays on the rules path** until #333 lands (6.9.0,
  before #328 removes the rules path). RNA users see no change in 6.8.0 (33 of the tier's 411
  runs). This changes #331's "done when" (all sub-issues closed): #333 moves to 6.9.0.
- **C: no flip until RNA is ready.**

### D4. The milestone

- **A (recommended): 6.8.0 keeps the path to the default; the rest moves to 6.9.0.**
  - Keep (36 of the 58, plus #364, #397, #401 and the fault ticket): #420; #429 (to close now);
    #331 with J1 to J6 (#332 to #337); #364, #397, #401,
    #405, #406, #410, #414, #418; #417, #425, #290, #276, #293; #412, #150, #312; #313 with #195;
    #261 with #111, #112, #128, #145, #146; #306, #408, #360; #266 and #275 (truth sources for J3);
    #318.
  - Move (22): #127, #132, #138, #177, #178 and #409 (with #333, under D3-B), #179, #180,
    #212, #258, #259, #260, #262, #263, #267, #268, #273, #274, #314, #315, #316, #361.
- **B: keep all 58.**

### Decided (2026-11-12)

The operator took the four recommended options: D1-A, D2-B, D3-B, D4-A.

**D3-B amended (operator, 2026-11-17: "Judge is eventually shared by both so if the optimization plan
dont include RNA its twice the effort"; then "R1 (a), R2 (c)"; `335-phase2.md` §3.9).** #333 (RNA under
the judge) comes back to 6.8.0 and is built in this cycle as an opt-in, so the speed work is built once
for DNA and RNA. RNA's default switches to the judge at the freeze only if it passes DNA's bars; else
RNA stays on the rules path in 6.8.0 and DNA's flip goes ahead.

D3-B changes D4-A's lists. The draft kept #333 (J2, RNA under the judge) with #331's sub-issues
and #293 (a per-read reading flank in a short exon; RNA, validated on FORTE) with the acceptance
rows. Under D3-B, RNA stays on the rules path in 6.8.0, so both move to 6.9.0 with #409 and #178.
The lists are then:
- Keep in 6.8.0: 34 of the 58, plus #364, #397, #401 and the fault ticket.
- Move to 6.9.0: 24 (the 22 above, #333 and #293).

#331's "done when" changes with D3-B: its item 3 ("RNA mode runs under the judge, validated on
FORTE") moves to 6.9.0 with #333. The change to #331's text was posted on 2026-11-13, after the
operator read its draft ("send it").

## 3. The plan in order (with the recommended options)

Each count-changing step has a plan page with its bar fixed first (`docs/harness/plan-first.md`,
the 6.8.0 trial). Its options are emulated from the batch680 arms where they can be; there is one
final build per step; every step tests every data type. The models are chosen per task: Fable for
research and adversarial reviews, Opus for deep reasoning, Sonnet for routine work, Haiku for
mechanical scans.

### Stage 0: housekeeping (no count; small)

| Step | What | Who |
|:--|:--|:--|
| 0.1 | Close #429, fixed by #430 (the closing comment shown first) | me, on "send it" |
| 0.2 | Add #425 to #420; give #364, #397 and #401 the milestone; the moves of D4 | me, on "send it" |
| 0.3 | Retire #430's builds and worktree; the housekeeping script for the old worktrees | the operator approves the script plainly |
| 0.4 | Greptile's review credits (it reviewed none of #432 to #434) | the operator |
| 0.5 | Record the trial's item 1: #430's page met every bar (1 round, no condition added, 1 build, no HPC, 0.39 M agent tokens) | me |

**Posted 2026-11-13 (operator: "send it"):** 0.1 and 0.2; #367 (the SNV tie rule with a confident
third base) got the 6.8.0 milestone and stays under #332, which is under #331; #333 moved under
#328; #331's item 3 and #420's body changed, each with a comment; the fault ticket is #435, a
sub-issue of #331. 0.3 and 0.4 are open. #259 (package B) is in 6.9.0 while #276, #290, #306 and
#360 under it stay in 6.8.0, as D4-A's lists give.

### Stage 1: the facts that set the rest (measurement only; no count code)

| Step | What | Done when | Model |
|:--|:--|:--|:--|
| 1.1 | The judge fault: a ticket, a plan page (the trial's item 2), a trace-only build at the two places | the mechanism is named, with a worked example | Opus; a Fable review |
| 1.2 | Read the 11 unread rows and the 2 unnamed A rows; then the 152 rows above the sign-out that are not SNV or DNP; then the 48 rows the judge brings into the margin | each row is in a class that is decided, on a ticket, or new | Opus for the classes; Haiku for the scans |
| 1.3 | Sort J1's 98 DNA failures: a decided rule the judge breaks, or the rules path's behaviour | a table for the operator; no test edited | Sonnet |
| 1.4 | Speed sizing (D2-B): one HPC batch, a local profile, a survey of options | each option has a measured or bounded gain | Sonnet for the runs; Fable for the survey |

### Stage 2: the count decisions before the default

| Step | What | Note |
|:--|:--|:--|
| 2.1 | Fix the judge fault (from 1.1) | before any class below (D1-A) |
| 2.2 | #405: which off-anchor reads count in DP (the trial's item 3) | decided 2026-12-31: every allele, under the judge (RJ-38, `405-depth-rule.md`) |
| 2.3 | #401 with #306: a found allele's 5% share (with the tied plan's part 3) | #401 decided 2027-01-01: the share stays, a tie is partial, and the search for unlisted alleles is built in 6.8.0, before #331 (RJ-25, `401-found-share.md` §9); #306 decided 2027-01-01: the line stays sharp, with no note, and the tied plan's part 3 is not built (§10) |
| 2.4 | The MNV and delins family: #397 part 2, #364, #410 (#414 is closed; what it left is in #397) | the operator: "Decide it with this ticket's MNV family" |
| 2.5 | #418: the judge weighs every allele a REF read reaches | the stopgap goes at the flip |
| 2.6 | The new classes from 1.2 | each on its own page |
| 2.7 | A new baseline batch on the settled code (all four sets, local) | the arms for stages 3 and 4 |

The trial's verdict comes after 2.2: every bar on two of the three items, and bar 2 on all three.

### Stage 3: speed (count-neutral by construction)

#335 with #150, #312, #412 and #406, built in the order of the gains measured in 1.4. Each change
proves that it moves no count (binning invariance; every arm identical). Done when the floor holds
on the pf71 kit (HPC) and the judge stays within 2 times the rules path's wall time per arm; or,
where the judge is more accurate, when its ratio to the C++ tool is at most 1.5 in every cell of the kit; a
cell above 1.5 goes to the operator (amended 2026-12-01 and 2026-12-24, §1.4). **The speed bar is met
2026-12-23** (pf137, the engine of PR #479). Still open in this stage: #406's time and memory
(`335-joined-memory.md`); R3 and #406's count rule merged 2026-12-30.
The four older tickets, sorted 2026-12-24 (#150 and #412 closed that day on the operator's word):

| Ticket | What it asked for | State | Proposed |
|:--|:--|:--|:--|
| #150, reading deep regions | one slice of the reads per row; each read's end once; a narrower fetch; `libdeflate` | all merged (S2 #443, S1 #439, S5 #462). ACCESS 20,000 × 1, default path: 43.3 s in October, 8.7 s now; the C++ tool 46 s | closed 2026-12-24 |
| #312, small speed items | slicing; no `polars` at start; the log level; the GTF once; a faster allocator | merged (S2, S4 #440, S1); the allocator is R3 (#479, 2026-12-30) | closed 2026-12-30 |
| | one verdict per read for the main, per-transcript and ASJD counts | not built; already in #333's list | stays in #333 |
| | decode threads; a FASTA reader per thread; rules-path items; `--trace` to a file | not built, not worth it: decode threads compete with the bin threads; the preparation takes 0.1 s for 13,472 rows; the default path is at 0.14 to 0.23 of the C++ tool; the harness has `plain_trace.py` | drop |
| #412, SNV rows handed to the judge | a profile; the floor checked; windows shared between rows | the first two done; the third not built. A routed row costs at most about 20 ms of CPU (25 in November). The local lists hold few: 30 of 585 panel rows, 0 of 649 production-like rows. If every row were routed, the run would cost what the judge's costs, at most 1.41 on the kit. RNA routes none, and in DNA the route ends with the default (4.5) | closed 2026-12-24 |
| #406, the mask copies | one cap per site; merged zones kept apart past it; the time and memory | not built. The copies double with each nearby change and only their number is capped, so memory can still get large (the growth table below) | stays in Stage 3 as the growth item, before the default (4.5); the count rule and the cap are decided (2026-12-25, `406-joined-lists.md`); time and memory are the step after it |

#406's third item, timed on HG002 (this Mac, `o335r3`'s engine against develop 3be1765b of November):

| Rows | Judge CPU, November → now | Peak memory now |
|:--|--:|--:|
| 13 rows around two listed insertions of 22.7 kb | 114 s → 107 s | 1.2 GB |
| 39 rows around listed insertions of 1.3 to 3.6 kb | 173 s → 92 s | 1.5 GB |
| 5 rows around listed insertions of 1.0 and 1.2 kb | 28.5 s → 9.4 s | 0.2 GB |
| 352 rows, the 12 most crowded insertions of 60 to 450 bases | not timed → 16 s | 0.3 GB |
| 3 rows each, single insertions of 30 to 1,500 bases | not timed → 0.3 to 0.4 s | 0.1 GB |

On HG002 the cost is in insertions above 1 kb with listed neighbours, and the cap of 64 sets was not reached at any of
13,463 site builds of its `sv` set (9 rows of the pile-up below were not run), nor in the gate's logs (seven other
HG002 sets and the fill-out). Our own data shows more: see "On our own data" below.

**Growth** (the operator, 2026-12-24: memory and time must not grow exponentially). Measured on HG002 with
`o335r3`'s engine, the judge, one thread, this Mac. The nearby changes are made-up one-base deletions added to a real
insertion with a listed neighbour whose base the guard masks:

| What grows | Judge CPU | Peak memory | Shape |
|:--|:--|:--|:--|
| Listed rows, 20,000 → 40,000 on one BAM (pf139, HPC, wall) | 2.99 ms (ACCESS) and 1.82 ms (IMPACT) for each added row | not read here | straight line |
| SNV rows 2 bases apart, 1 → 64 | 0.2 → 1.1 s | 62 → 82 MB | straight line |
| Deletions that overlap at one place, 16 → 32 → 64 | 0.8 → 1.9 → 6.7 s | 83 → 94 → 176 MB | about the square of the rows at the top; not exponential |
| Reads at one SNV row, 1/32 → 1/2 of the pile-up below | 1.2 → 14.5 s | 80 → 233 MB | straight line |
| Length changes within a read of a 401-base insertion, 0 → 6 | 0.3 → 1.1 s | 84 → 487 MB | **doubles with each**, then the stop: 0.9 s and 103 MB at 7 |
| The same at a 22.7 kb insertion, 2 → 6 | 24 → 116 s | 0.5 → 4.0 GB | **doubles with each** in the graph's size |

- **What the cap is.** `ZONE_MAX_ALTS` counts sets of nearby changes (64, so 6 changes that can all lie together). It
  is not a memory limit. A copy holds the insertion's own bases, so the size is copies × insertion length, for each
  thread. The thread's 128 MB budget stops the caches, not one read's own need.
- **How often.** Of the set's 13,463 site builds, 110 lay these masks: 53 with no nearby change, 48 with 1 to 3, 9 with 4 to
  6, none past 6.
- **A lower cap is not the way out**: past the cap a read is scored on another layout, which can change a call, and
  speed is not bought with accuracy. Two ideas that may keep every result, neither tried: do not copy the inserted
  bases that no read from the anchor can reach; share the copies whose masks are the same.

**On our own data** (the operator, 2026-12-24: the decision must not rest on HG002 alone). The judge arm's lists of
batch680 (378 tier, 155 `across`, 328 WES), and `o335r3`'s engine on their BAM slices, one thread, this Mac
(`harness/r3/joined406*.py`; the CPU times were taken on a busy machine, so read them as sizes):

- **One sample's own list does not reach the copies today.** In the 861 finished judge runs, the masks were laid once, with no nearby
  change, and the cap was never passed. The lists hold 23 insertions of 50 to 90 bases, with at most 1 length change
  near one of them.
- **A joined list is not** (every sample's rows over one BAM, a cohort fill-out's shape). One place holds 25 different
  insertions of 15 to 90 bases from different samples:

| Place (tier, and one ACCESS place) | Rows, length changes | BAMs | Own list, CPU s | Joined list, CPU s, median and most | Peak memory |
|:--|--:|--:|--:|--:|--:|
| the 25 insertions | 30, 25 | 34 | 0.4 | 27, 209 | 265 MB |
| two with 8 and 11 length changes | 54 and 45 | 128 | 0.4 | 4.5 and 7.9, 16 | 140 MB |
| the other five | 3 to 25 | 81 | 0.4 | 0.4 to 2.3, 3.6 | 94 MB |
| ACCESS, 38 length changes | 159, 38 | 5 of 16 | 0.5 to 4.4 | 57, 138 | 423 MB |

- **The shape is about the square**, not exponential: at the first place 1, 3, 6, 12, 18 and 25 insertions take 0.5,
  0.8, 1.8, 6, 14 and 31 s (power 2.1). The time is in the scoring: each row's site has a state for each other row, on
  a graph that holds them all. The default path takes 1.1 to 1.7 s for the 25
  (the whole joined list: median 1.1 s, most 30 s). At this power 100 insertions would take
  about 10 minutes a BAM (a projection).
- **The cap is passed there, in all 34 BAMs** (2,832 times), and it changes counts: with a measuring copy
  whose cap is 4,096 (never passed), 28 of 1,020 rows differ, all at two SNV rows and all in the REF counts. The cap
  loses up to 93% of the REF reads the judge otherwise keeps there. Without the cap the 34 runs take 1,753 CPU s
  against 1,205, and at most 397 MB against 238.
- **The larger loss is not the cap's.** At those two SNV rows, REF reads summed over the 34 BAMs:

| SNV row | Depth | Default path | Judge, the row alone | Judge, joined list, no cap | Judge, joined list, cap 64 |
|:--|--:|--:|--:|--:|--:|
| 1 | 29,645 | 29,146 | 28,854 | 5,476 | 4,627 |
| 2 | 31,812 | 31,080 | 31,079 | 11,317 | 10,293 |

  The ALT counts stay (60 to 62, and 420), so the VAF rises about 6 times at row 1 (0.2% to 1.3%) and 3 times
  at row 2 (1.3% to 3.9%). **One listed insertion is enough** where it copies the SNV's base: beside one 90-base insertion the judge keeps 9%
  of the depth as REF reads instead of 92% (3 BAMs), beside insertions of 57 to 72 bases 32% to 42%; insertions that do
  not reach the SNV take none. Such a read also fits "the insertion, with the SNV in the other copy". No flag says it (`TIED_WITH` names reads that carry a change). In one sample's own list it is rare: in
  the November build's runs, of 112 rows with an insertion of 15+ bases within 150 bases, 2 keep under 70% of their REF reads (the lowest 67%).
- **REF is lost at the seven other places too** (209 BAM and list pairs, SNV and MNV rows): the default path counts 3,990,611 REF reads, the judge
  3,594,933, of 4,116,407. The ALT counts stay.
- **The cause is now traced** (2026-12-25). The insertion can lie on either side of the SNV. A REF read that ends inside the copy, or starts inside
  it, fits "the insertion, with the SNV in the other copy" whole. So the share lost is about the insertion's length ÷
  the read length: a plain string test with no gbcms code gives 91% for 90 bases and 100-base reads.
- **Decided 2026-12-25, in its own plan:** `406-joined-lists.md` (which reads count REF, the cap, the time). An idea of 2026-12-24, to leave a listed allele out of a site where no read
  carries it, is withdrawn: REJ-20261031-001 rejected it before (it breaks invariant 7). It would not cut the time
  either: at the insertion rows the time is in the rival alleles' own graphs.
- **The speed bar's kit holds no such place**, so "met" (1.5 in every cell) says nothing about a joined list.
- **Not covered:** RNA (the judge refuses it in this build; the FORTE lists hold no insertion above 1 base), WES (its
  lists hold no insertion of 15+ bases near another change), and lists of a whole cohort. For those a counts-only
  census of the study files ran (`harness/r3/long_ins_census.py`); its output is for the operator to read.

Seen on the way, in none of the four tickets: at a pile-up in chromosome 3's centromere (26,000 to 32,000 reads a
row on a 35x genome), the judge takes about 100 s a row. The default path does all 13,472 rows of the set in 11 s.

### Stage 4: the default

| Step | What |
|:--|:--|
| 4.1 | J1 (#332): a decided rule that the judge breaks gets a red test, then the fix; an expectation that encodes the rules path changes only after an operator notice (one notice per group from 1.3) |
| 4.2 | J2 (#333), by D3 |
| 4.3 | J3 (#334): every data type and input; two truth sources (HG002, #266; the spike-in arm, #275, or the oracle: the operator chooses on the page); `--min-baseq` 0, 10, 20, 30 with #408 and #360 |
| 4.4 | J5 (#336): the HPC gate (each batch asked for first) |
| 4.5 | J6 (#337): the defaults flip (CLI, Nextflow); the rules path is deprecated; the 14 TEMPORARY switches go, each keeping its decided default (#313); `--rescue-homopolymer` goes (#261, which closes #111, #112, #128's half, #145, #146); the migration notes name `TIED_WITH`; the acceptance rows close |

### Stage 5: the release

#318 (the pre-release review); the speed floor on the pf71 kit for the new default; the release
gate; the tag (the operator pushes it).

## 4. Risks

1. **Speed.** Under the bound: 1.41 times at the worst cell with V, R1 and R3 (pf137: ACCESS, 20,000 rows × 1
   BAM; 2.37 after phase 3, 5.3 in pf73). The ratio still climbs with rows: above about 24,000 rows on one ACCESS
   BAM it passes 1.5 (a known limit, `335-v.md` §11).
2. **The judge fault.** Its mechanism is not known; it may be a class, not two places.
3. **J1's size.** 98 DNA failures; each expectation change needs an operator notice. One notice
   per group keeps the operator's time bounded.
4. **RNA.** Without D3-B, #333 is the largest single build in the cycle, and it is not started.
5. **No bot review.** Greptile reviewed none of #432 to #434; each item's Fable review carries the
   load until the credits are back.
