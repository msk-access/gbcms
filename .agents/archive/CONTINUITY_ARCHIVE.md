# CONTINUITY archive

> Older sections of `CONTINUITY.md`, moved here so the file read at every session start holds only
> the current state ("Now" and "Next"). Newest first. Each section keeps its original wording and
> date; names and figures in it may be stale. When a "Now" section is finished, move it here.

## Now — #335, exact speed-ups (Stage 3; plan `docs/harness/plans/335-exact-speedups.md`; finished: phase 2 merged 2026-12-12, PR #463)

Started 2026-11-14 on develop 1b11ffea (#438 merged: the judge fault fix RJ-35; #435 closed). The rule
(operator, 2026-11-14): speed is never bought with accuracy; a change is kept only if every output field
of every row is identical on every set, and the whole `--verbose` log too (from 2026-11-15).
- **Merged:**
  - S1, build settings (#439, develop 1992fcb4): LTO, one code unit, `libdeflate`, the Rust log cap held to
    each counting call. CPU over develop's on HPC (pf75, pf76): the rules path 0.52 to 0.78, the judge path
    0.76 to 0.96, RNA 0.67 to 0.73.
  - S4, RNA and small items (#440, 8a3966d8; its fix #441, 473e8920): the GTF and the editing database read
    once per run, keyed by the name as given and the resolved file; no insert size when mFSD is off; the
    sampled base qualities tallied in pieces; `import gbcms` without polars. RNA CPU 0.87 to 0.91; DNA
    within noise.
- **Dropped:** S1b (mimalloc): 0 rows differ, but 1 judge run in about 3,500 ended with a segmentation
  fault at exit.
- **Left:** S2 (shared scans), S3 (the judge's work done once), S5 (a narrower fetch per bin), and the
  judge's kernel (its own plan). The budget is spent: builds 8 of 8, HPC batches 3 of 3; the one rerun
  (0 of 1) is held for M2's two IMPACT cells on Gold 6348 nodes. More needs the operator's approval.
- **The floor, with S1** (pf73 times pf75, about +/-10%): the rules path 0.25 to 0.74 of the C++ tool's
  wall time; the judge path under 1 only at 1,000 rows x 1 BAM, 1.14 at IMPACT 5,000 x 1, 2.2 to 5.0 at
  the deep ACCESS and the 9- and 10-BAM cells. M2: the read call is 44 to 69% of the judge's CPU; M3: reads
  with best score 0 hold 85 to 87% of the scoring clock.
- **Harness:** the gate `batch680/gate335.py` (18 arms with three log arms and the RNA fill-out; baseline
  `fin682`, develop 1b11ffea); the frozen builds `src_s1c`, `src_s1d`, `src_s4b`, `src_s4c` and others.
  After #335 closes, the retirement checklist (`docs/harness/measurement-harness.md`).
- **Next (operator, 2026-11-16):** plan S2, S3 and S5 "meticulously including research and solutions for
  the source and class". The draft: `docs/harness/plans/335-phase2.md` (research in the session's
  `scratchpad/speed2/plan2/`). Approved 2026-11-16 11:14 as drafted (PR #442); D2 decided 11:50, (a):
  accept S5's log change; D3 (F1, F2 tickets) open.
  - Done: S2 with V (#443, merged; gate 0 differences on all 18 arms). S3a (gate 0 differences against
    `s2`; its PR): CPU 0.88, peak memory 1.37 on the HG002 SV judge arm, within the operator's limit
    (2026-11-16: memory may rise when time falls and accuracy holds, up to 2 times develop's peak before
    phase 2; above 1.5 times named). Builds 3 of 9, reviews 2 of 5.
  - Done: M4, the counter build (`335-phase2.md` §7). HPC, 2026-11-17, ACCESS 20,000 x 1 and 5,000 x 9: the
    read call is 92% and 89% of the judge's programme cost; 85% and 83% of all programme cost needs no full programme
    at L = -6 (93% and 92% at L = -8); the bound check finds 0 bad states. Again on develop 03b4376e
    (2026-12-01, local, 10 arms): RJ-36 changes none of these counts, so no new HPC run; the counters
    change no output (MAF rows identical on every arm); the gate gives 0 differences on all 18 arms
    (counters on, against develop `dev03b`; the next #335 builds are gated against develop 03b4376e or later).
  - Done: source fix B (F2-a, decided 2026-11-18 as D6, with D7; register RJ-37), 2026-12-02: each copy
    of a read gets its own call at every memory budget. The gate gives 0 differences on all 18 arms against
    develop 03b4376e; CPU time and peak memory are unchanged within noise.
  - Done: S3b in the read call (branch `feature/335-s3b-read-call`, commit 635d4086, PR opened
    2026-12-09). A bit-set certificate cut at L = -8 settles a widened narrow band when the shift is 16
    bases or more past the slack (`CERT_SHIFT_MIN`); a gate sends reads with 3 or more unexplained graph
    gaps to the programme; the programme keeps develop's own walks; `interior` is always inlined. No count
    changes: the 18-arm local gate gives 0 differences; HPC pf92 (8 production cells, both paths, 3
    repeats) 0 rows differ on 441,000 MAF lines per path. CPU against develop: local HG002 insertions
    0.75, tandem repeats 0.76, panel 0.90; HPC judge path 0.980 to 1.009, rules path 0.980 to 1.017
    (pf93, 12 repeats on the one cell that read 1.038 in 3: 1.001). The production cells stay level.
  - Merged to develop on 2026-12-11, PR #458: source fix A (A7, D5) with the wide read in one step of 16 Mb
    (D10) (plan `335-source-fixes.md` §8, §12.9). The 18-arm gate gives 0 differences; HPC pf95 0 rows differ
    in 450 MAF comparisons. Three rules-path cells over 1.03 of develop's CPU are accepted (IMPACT 1,000 x 1 at
    1.069; two cells at about 1.03; decided 2026-12-10). The review's last finding, a failed reopen after a
    look-ahead read error, is an accepted limit with two stronger tests (O3, decided 2026-12-11; plan §13),
    branch `fix/335-reopen-test` (worktree `.claude/worktrees/335-a7`).
  - Next: S5 after source fix A (A7, D5), rebased and gated again; S3c; then pf77 and pf78 on HPC (the
    operator's yes first). The floor gap at the deep ACCESS and 9- and 10-BAM cells (2.2 to 5.0) is still
    open. HG002 SV (deletions of 50 bases or more) stays slow: no #335 option targets that class.
  - Measured: M5 (local shares, `plan2/measure/MEASURE.md`): the site build is 45-58% of the judge on
    HG002 and a deep panel (14% at ACCESS on HPC). M6 (pf75): one sample keeps its 4 CPUs 86-98% busy on
    the judge path, 53-94% on the rules path.
- **Two findings outside #335** (from the code, not reproduced; own tickets): F1, the junction judge's
  scan reads past the one-row geometry's fetch (invariant 1, test geometry only); F2, the verdict cache's
  key leaves out qualities, so a rare duplicated record can get another call between runs.

## Resume here — #334 merged (2026-12-01 12:40; finished: #335 phase 2 merged 2026-12-12)

RJ-36 (#334/#333, reads that end inside a run) is in develop: PR #447, merge commit c5aacd9e. It holds 3fabd4ee
(the rule) and 4b83e3ad (Greptile's one finding: an MNV read with another run length keeps its block's N flag, so
`n_count` and mFSD's N class keep it). Merged at the operator's word ("Merge now") with one check not run: the macOS
arm64 Python 3.14 wheel test (GitHub had no macOS runner; the re-run was queued). Every other check passed.
Issue #334 (J3, acceptance at the default) stays open, so the `d334/` builds stay (retirement checklist). Open in
the register (`docs/reference/read-judgment.md`): an MNV row's own call and the REF guard's look differ; the two
paths admit a block in an end insertion differently. Speed floor amended (operator, 2026-12-01: "if we have higher
accuracy then we can compromise on speed, but it should not increase linearly"; memory `speed-floor`). The bound,
decided the same day ("yes, level ratio, max 1.5x"; "we should always aim for fast but if not possible the max is
1.5 for more than that we need to discuss"; "again accuracy is the key"): aim for faster than the C++ tool; only
where the judge is more accurate and cannot reach that, its ratio stays level as rows, BAMs and depth grow, at most
1.5x in every cell; above 1.5x, discuss with the operator, never cut accuracy. Today's cells reach 2.2 to 5.0.
The #334 trial worktrees are retired: patches and an index in `d334/patches/` (`WORKTREES_RETIRED.md`).
Next: "Next — 6.8.0" below: #335 speed (M4 done 2026-12-01; source fix B done 2026-12-02; S3b in its PR 2026-12-09;
S5 after fix A; S3c; then pf77/pf78 with the operator's yes), #333 the RNA
judge (plan `docs/harness/plans/333-rna-judge.md` §7), #334 acceptance, #331 the default flip, the release.

## Resume here (2026-11-18 21:55, before a machine restart; finished: #335 phase 2 merged 2026-12-12)

#333 (the RNA sequence judge) is mid-measurement: read `docs/harness/plans/333-rna-judge.md` §7, its last entry
("machine restart at 22:00; where to resume"): the scratch copy, M14 done, M16's HPC job ids, and the next steps.
Nothing of #333 or #335 phase 2 is committed; this worktree's docs edits are uncommitted too.

## Resume here — #334 (2026-12-01 09:50; finished: PR #447 merged 2026-12-01 12:38)

#334/#333, reads that end inside a run: DECIDED as RJ-36 (`docs/reference/read-judgment.md`, with the MNV part (4)
and the mate step; memory `run-length-reads`). Landing: branch `feature/334-run-length-reads`, worktree `334-land`,
uncommitted; the code and tests equal `d334/patches/a1r_fix5b.patch` (a1q2 and the fixes of review d; the operator,
2026-12-01: "Ok go with recommendations"). Review d (`d334/review_probes/d/SUMMARY.md`): all four findings fixed,
probes rerun in `logs_r5/`, 5 new tests. a1r measured on every data type (2026-12-01; plan §7): the judge's counts
equal a1q2's; patients and FORTE equal; HG002 RNA FN and FP equal, AD never moves; speed CPU 0.97 to 1.04, memory at
most 1.07. Next: the gate, then "send it" before the commit, the PR into develop and Greptile. Open in the
register: an MNV row's own call and the REF guard's look differ; the two paths admit a block in an end insertion
differently. Plan: `docs/harness/plans/334-run-length-reads.md` §7, last entries. Tools:
`~/test/gbcms/harness/d334/bin/` (measurement-harness.md, "Known effects").

## Before — 6.7.0, an interim release: the gate and the release (2026-11-06 to 2026-11-10)

**Decision (operator, 2026-11-06):** "it does not make sense to do speed if we are still making
changes to counts". 6.7.0 ships with the count changes merged. Every open 6.7.0 ticket moved to
6.8.0 (tracker #420); only the cycle tracker #196 stays, to close with the release.

**In 6.7.0 (merged to develop):**
- #297, one unit-count rule for long deletions in repeats (#404).
- #264, equal windows for long insertions (#396), and the judge-path follow-up (#413).
- RNA #292 option B: a splice lowers no base's quality (RJ-31), with the partial-span rule RJ-17 (#415).
- Class plan B, "tell what the read reaches" (#419; closed #394 and #398):
  - every listed allele that meets the site is a candidate, with no floor;
  - a read counts REF only where it tells REF from every candidate whose difference it reaches;
  - a long delins has a core (50 or more REF bases replaced);
  - an SNV row beside a listed indel or delins is counted by the judge, also under the rules.
  - HPC rq3 and rq4: every bar passes. rq4 equals rq3 on the rules path in all 1,078 runs; the
    judge path moves only #413's shape (partial to depth only at insertions of 50 bp or more).
- RNA package 3's lean path (#423; closed #343 to #346 and #359): ASJD makes the same sibling
  calls as the main counts; three pins; RJ-32.
- `--rescue-homopolymer` is deprecated (#421) and removed in 6.8.0 (#261): hp1 found that the
  twin wins at 1 of 20 candidate rows.
- The sequence judge, opt-in (`--read-judge sequence`), with its follow-ups.
- Platforms: the RHEL 8 wheel, one abi3 wheel, the macOS arm64 wheel, the multi-arch image and
  Apptainer in CI (#233 to #237); macOS CI on `macos-latest` (#399, #407).

**Release steps:**
1. The speed floor (the operator's standing rule, before each release): **met in all 8 cases.**
   pf72 on HPC, the release candidate rc670 (develop f7293618), C++ GetBaseCountsMultiSample 1.2.5
   against the rules path on pf71's production tasks, 3 repeats each (7650328; 7650331, 7652235).
   Rules wall time over C++'s: 0.39 to 0.57 for 1 BAM at 1,000 and 5,000 rows; IMPACT 1 × 20,000
   0.51; ACCESS 1 × 20,000 0.94 (as in October); fill-outs IMPACT 10 × 5,000 0.55 and ACCESS
   9 × 5,000 0.74. Against pf71 (develop fe34f443), five ratios are lower and three are slightly
   higher: IMPACT 1 × 5,000 0.462 (0.452), ACCESS 9 × 5,000 0.740 (0.725), ACCESS 1 × 20,000
   0.944 (0.942).
2. This record, the plan-first result and the plan pages (PR from `chore/plan-first`).
3. `release/6.7.0` from develop: the version, the CHANGELOG section, the gate; a PR to main. The
   operator merges; the tag publishes. Then main into develop, develop to 6.8.0-dev, and #196 and
   the milestone close.
   - The gate (2026-11-09/10, the 6.6.0 tier on local slices; CHANGELOG "Release gate"): 411 of
     411 runs in both builds, every changed cell attributed. 23 strata fell more than 5 points; read
     by read, 94 of the 136 rows that left the margin are above the sign-out. Each of the 19
     signed-out rows at AD 0 was checked on its own (operator, 2026-11-09: "check and understand
     each"); the operator kept the two decided causes (one molecule, one allele; the reads carry a
     larger allele) and, on 2026-11-10, chose not to fix the rules path for the three gap shapes:
     the sequence judge counts them, and 6.7.0 ships with them as known issues (#417, #425, in 6.8.0
     under #331).
   - The sequence judge on the same panel (`--read-judge sequence`): 408 rows leave the sign-out
     margin, 348 of them above it (138 DNP rows). Its read-by-read check is the first 6.8.0 task
     (#331); the tool survey for #417 and #425 is in the harness (`judge680/`).
   - Done 2026-11-10: the operator merged #426 into main with a merge commit (0f5c1f0b); main went
     into develop (a fast-forward), and develop moved to 6.8.0-dev.0. The operator pushed the tag
     `6.7.0` (the app's auto-mode check stopped the agent's push); the release workflow passed every
     job: PyPI `gbcms 6.7.0`, `ghcr.io/msk-access/gbcms:6.7.0` (amd64 and arm64), the GitHub Release
     (Latest; its checksums equal PyPI's). #196 and the 6.7.0 milestone closed.

**Plan-first:** the trial did not meet its bar (`docs/harness/plan-first.md`, "Result"). Operator
2026-11-06: try it again on the 6.8.0 work, with a new bar fixed before the first count-changing
build.

**Open:** the guard's masks depend on `--min-baseq` (#374); the SNV tie rule with a confident
third base (#367); Nextflow resources wait for the sweep (branch `feature/nextflow-resources`, local).

## Before — 6.7.0: the count-changing class plans, one at a time (2026-11-03 to 2026-11-05)

**Merged to develop (2026-11-02/03):**
- #297, the unit-run rule (rule X: a listed allele is always a candidate) with Greptile's three fixes (#404).
- #264, long-insertion windows (#396), and its follow-up (#413, judge path only):
  - one mask copy per read;
  - read-on by path columns;
  - the tie window check;
  - the full class rule: a change a read cannot place is a plain alternative, and copies are made only for the changes its best path spans;
  - the kept graph sets are charged to the cache budget.
  - z68 measured it: every HG002 class equals develop, the patient views pass 24 of 24, and the rules path is byte-identical.
- RNA #292 option B (operator 2026-11-02/03): no junction penalty on any path (RJ-31; it reverses the penalty of 2026-05-04), with the decided partial-span rule RJ-17 (#415).
  - Measured on FORTE: delins at bar 30 go from 280 to 173 (p292d). The reads losing ALT are spliced, with the event 0-4 bases from the junction, and their own bases read REF.
  - DNA mode is byte-identical.
- CI: macOS on `macos-latest` (#399); the macOS wheel's minimum version is checked on the tag and on each binary (#407).
- Agent rules: read the bot review before ready or merge (#403); the gate covers only the tree it ran on, and cherry-pick and merge commit too; never list a patient folder; own-gap for every state is rejected (#411).
- #402 (the PHI read guard) is closed unmerged. It is being rebuilt as a separate, tool-agnostic project (agent-guards; DESIGN.md and KICKOFF.md in `~/Documents/Github/agent-guards`, the operator's own session).

**In progress: the class plan for site candidates and REF** (`docs/harness/plans/site-candidates-ref.md` on `chore/plan-first`):
- Operator 2026-11-02: option B, "tell what the read reaches". It reverses RJ-25's REF clause.
- Branch `fix/ref-what-the-read-reaches` (local, f3c6565e), on both paths:
  - every listed allele at the site is a candidate (no floor);
  - REF where the read tells REF from every candidate it reaches;
  - the delins core by REF bases replaced (50 or more).
- Rules path only: SNV rows with a listed indel or delins at the site are judged by the sequence judge (#398; operator 2026-11-03).
  - It removes 1,230 patient wrong-ALT reads.
  - Speed is accepted for now and ticketed (#412). Patient lanes run 1.12x slower.
- rq1 failed three rules-path bars. Two causes were found and fixed: the candidate test now reads the event's own flank, and reach is measured on the allele's unmasked difference. The third, the delins gap between the paths, is older than B and is ticketed for #331 (#414).
- **Running on HPC:** rq2 (6731328; 6731367, 6731384). Next steps:
  1. copy back rq2R and rq2S, and score them against n105 and rq1. The bars: the panel INS-1 class and HG002 INS 1-9 on the rules path; 24 of 24 views on the judge path; no wrong-ALT;
  2. a fresh review;
  3. the PR. Close #394 (superseded by B) and #398 with it.

**Plan-first trial:** branch `chore/plan-first` (local) holds the template and the plans (audit, #297 close, C2, #292, site candidates). The measurement records are in `~/test/gbcms/harness/plan670/plan-first/`. Next: write the trial's result against its baseline bar, then open its PR.

**Tickets opened 2026-11-02/03:**
- #405: DP for off-anchor reads.
- #406: the mask-copy cap per state graph, with the measured memory.
- #408: at `--min-baseq` 0, a base with no evidence counts.
- #409: a piece too short to place its own bases, at a read's end or between two junctions (RNA B's limit).
- #410: a listed MNV and an insertion carried together.
- #412: the routing's speed.
- #414: the delins gap between the paths.

**Cleanup waiting for the operator:** the worktrees and builds of the merged PRs (macfloor, rules1103, rna292b, f264b) and the RNA measurement builds, to the Trash, by the retirement checklist.

**Open:**
- the guard's masks depend on `--min-baseq` (#374);
- the SNV tie rule with a confident third base (#367);
- Nextflow resources wait for the sweep (branch `feature/nextflow-resources`, local).

**Scope change (operator, 2026-11-05): "we have built enough to move this to next release".** Packages 4 to 7 moved to 6.8.0 (tracker #420), with #290, #293, #178, #408 and #409. #304 is closed (the judge shipped opt-in).

**Next (6.7.0 finishes with):**
1. Class plan B (PR #419; closes #394 and #398).
2. Package 3's lean path: the pins #344, #345, #346 and #359.
3. The homopolymer deprecation (#421).
4. The truth arms and the HPC gate (#266, #267, #268, #275).
5. Speed: #412 (the routing's cost on the default path), #312, and the C++ GetBaseCountsMultiSample 1.2.5 floor on the production profile. #335 and #406 are 6.8.0's, with the judge default.
6. Clean-up and the pre-release review (#313 to #316 under #318).
7. The small items.
8. The release.

**6.8.0 (tracker #420):** #331 (the judge default, with #405, #406, #410, #414, #417 and #418), #259, #261, #180, #274, #361, #178, #408 and #409.

### Next, as it stood — 6.7.0 work packages (operator, 2026-10-23: the recommended order; packages 4 to 7 moved to 6.8.0 on 2026-11-05)
Tickets that answer the same question, or share code paths and measurements, land together.
- **Count-changing packages** run one at a time. Each starts from develop on its own branch,
  goes red-first, gets an adversarial review, and is measured on every arm with the checks
  above.
- **Output-only and hygiene items** run alongside in their own worktrees.
- **Then** D9–D12 on HPC, and one 6.7.0 freeze and gate.

| # | Package | Tickets | Why together | First step |
|:--|:--|:--|:--|:--|
| 1 | Co-annotated alleles (**done**: #305 closed, #246 parked into 2) | #305, #246 | the AD-claiming guard and RJ-5/RJ-25; one measurement set: the cluster-aware check, the compound-het arm, the panel and gate clusters | #305 read by read on the data in hand; then #246, whose SNV sibling still claims the read through its own uncontested call |
| 2 | Repeats: unit counts and placement (**merged**: the sequence judge, #304 closed because it shipped opt-in, and the default in 6.8.0, #331; #297 in #404; #264 in #396 and #413) | #290 (moved to 6.8.0), #301, #297, #144, #304 (closed); #264 (docs); #246 | one question, in four code paths: which length of a repeat a read carries when the aligner placed it elsewhere. One acceptance metric: VAF at germline hets in repeats (long insertions 0.441 on HG002) | decide the architecture first. Measure #304 (a whole-read haplotype judge) on every arm as a prototype against targeted fixes, then build; #264's documentation with it |
| 3 | RNA read judgment (**#292 merged** in #415, B: no junction penalty; #293 and #178 moved to 6.8.0, 2026-11-05; #420) | #292, #293, #178 | the spliced-read path; FORTE | #292's three prototypes, measured (decided 2026-10-17) |
| 4 | Evidence outside the aligned bases (**moved to 6.8.0**, 2026-11-05; #420) | #177, #212, #179 | read admission and clipped bases (RJ-10, RJ-13); WES and HG002 without realignment | #212 first: the fragment end bounds what a clip may hold |
| 5 | Guard statistics and artifacts (**moved to 6.8.0**, 2026-11-05; #420) | #306, #180 | telling a recurring change from an error or an artifact (fragment shares, pair orientation; #302 added the binomial orientation veto) | count the rows near the 5% line; decide #180's form |
| 6 | Homopolymer twin and decomposition (**moved to 6.8.0**, 2026-11-05; #420) | #111, #112 (#145, #146), #128 | the opt-in `--rescue-homopolymer` path | decide fix or retire (#111); retiring closes #112, #145 and #146 |
| 7 | Complex-event read-on (**moved to 6.8.0**, 2026-11-05; #420) | #274 | RJ-9 for delins | measure in the engine, then decide |
| P | Output and reporting (parallel) | #273, #227, #132, #127 | no count change | #273, then #227 (it feeds the QC summary); close #127 unless a pipeline needs it |
| H | Hygiene (parallel) | #284, #216, #219, #138, #150, #195 | no count change | #195's fallback path is one Phase 3 never reaches: fix it or retire it |
| D7 | Platforms (parallel) | #232 (#233–#237) | infrastructure | as planned |
| G | Truth arms and the gate | #266, #267, #268, #275 | the HPC gate | the D12 settings on #275; HPC when available |

**Order (operator, 2026-10-23; packages 4 to 7 moved to 6.8.0 on 2026-11-05):** 1 → 2 (decision, then build) → 3 (lean path), with P,
H and D7 alongside; then G, the freeze and the gate. The packages are recorded on #196;
the A–F parents stay as they are.

## Before — 6.7.0 package 2: the sequence judge and its follow-ups merged (2026-10-31)

**Merged to develop** (all opt-in under `--read-judge sequence`; the default path is unchanged):
- the sequence judge itself (#363);
- the call examined on the traced path, path-align (#370), and the clean-up that tells preparation the judge (#373);
- the repeat-aware band floor (#375);
- found alleles written past the guard's masks, the indel twin of RJ-28 and the shared-indel note `INDEL_SHARED` (#377);
- path steps kept only for the states a call can examine (#378);
- one 128 MB memory budget per thread for the row caches and the work space (#379);
- harness: the HPC guard hook (#362), the PHI sanitizer-first rule (#372), labels after their plain meaning (#376).

**Final develop check** (HPC, develop fe34f443, every arm): the default path is byte-identical to develop
a2ca57c1; the judge path is byte-identical to the measured lanes (the floor's and the found-allele
change's moves, nothing else). Two HG002 reads (three calls across arms) move only with the floor and
the found-allele change together; both were traced, and both final calls are right: each read fits a
long listed insertion nearby equally on every haplotype, so it is depth only.

**Merged 2026-10-30/31:** the band rule for long listed insertions, whole-read variant (#388, #369);
the stale fallback scores (#382, #195); the docs build notice (#381); the RHEL 8 wheel without
OpenSSL (#383, #234) and one abi3 wheel for Python 3.10–3.14 (#387, #235); the measured differences
from GetBaseCountsMultiSample 1.2.5 (#386); record updates (#380, #384). Closed with the judge's
fix: #301, #144 (status note: its count rests partly on reads RJ-23 calls depth only) and #246.

**Order (operator, 2026-10-31):** all count-changing work first, then speed, then code clean-up.
The platform PRs (#389 Apptainer, #236 arm64 image, #237 macOS wheel) and the spike-in truth set
(#275) continue alongside, as they change no count.

**Speed floor** (`.agents/memory/speed-floor.md`): production-size benchmark on HPC against the C++
binary 1.2.5 (`kit/run_prod.sbatch`, `pf71.*`). The default path meets it in all 8 cases (1.4–2.4×
faster; ACCESS 1 BAM × 20,000 rows about equal); the judge does not from 5,000 rows up (1.3–5.2×
slower). The plan for the judge is on #335, after the counting work; #150's profile is the start.

**HPC works** (kit, ledger and copies in `~/test/gbcms/harness/hpc/`): Linux builds equal the Mac
builds byte for byte; up to 300 jobs at once across our arrays (operator, 2026-10-30); clinical BAMs
one at a time, the work-folder copies in parallel; containers through Singularity
(`module load singularity`), cached in the work folder.

**Where we left off (end of 2026-10-31; resume Monday).** The working method changed today: decide by
class, not by row (`.agents/rules/decision-protocol.md` §3, merged in #393), and **plan first**, a
one-page plan before a count-changing build, on trial (`docs/harness/plan-first.md` and
`docs/harness/plans/` on branch `chore/plan-first`, local, not pushed; the baseline and the audit's
files are in `~/test/gbcms/harness/plan670/{plan-first,audit}/`).
- **#297, the unit-run rule** (`fix/297-narrow-unit-run`, local; plan `plans/297-close.md`): rule X
  (operator: a listed allele is always a candidate; option (b) rejected, REJ-20261031-001), the close
  plan's F1–F7 and C1, and round 2's two fixes (90bb36b2). Both review rounds are used. **Running on
  HPC:** batch n104 (5601198, 5601227, 5601232) and the spike-in rerun (5601246, 5601261). Monday: copy
  back, score (patient oracles, HG002 truth, spike-in bar 7), look at chr4:660975 (AD 79 → 68 under the
  judge: a 4-bp insertion found on 3 fragments against 2 REF fragments), then the PR. Limits named in
  RJ-24 for #331: the judge's wrong-length read (depth, not partial) and F4.
- **#264, long-insertion windows:** PR #396, measured on z65 (patient sets 0 rows against the previous
  head; reviewed twice). Its only failing check is the macOS build, cancelled by GitHub's macOS 14
  brownout (ERR-20261031-001): merge the runner PR (`ci/macos-latest-runner`, operator: `macos-latest`)
  first, rerun the check, then merge #396. Long delins under the judge: #397.
- **C2, a listed allele of the ALT's length** (plan `plans/c2-listed-siblings.md`; branch
  `measure/c2-listed-siblings`, never for merge): A, B and C measured (batch c2a); the review found the
  rules path's REF loss is a scope bug and recommends **"A at the site"** (a listed allele whose span
  meets X's site is a candidate, on both paths and for REF; one beside it is context; the judge's site
  test). Operator: measure it. Monday: build it as a fourth switch value, run the rules lanes, trace the
  7 "true carriers lost", then the decision (round 2 of 2).
- **Tickets from the audit and C2:** #394 (the judge's REF tie-break, before #331; with the REF-tie
  split found by C2), #395 (four low hygiene items), #398 (rules path: reads that spell a listed
  allele reaching past the event count ALT).
- **RNA package 3 (#292):** the exon-edge aggregates are back (`~/test/gbcms/harness/hpc/out/p292a/agg`,
  58 of 58 tasks at Q20 and Q30, sanitized). The DNA check (5441299) was at pair 24 of 26; when it ends,
  run `kit/rna292_agg.sbatch p292b dna` (operator approved the aggregation job), then write #292's plan
  page with the measured junction rules and the DNA truth.
- **PHI read guard** (operator approved after a third slip of patient positions): branch
  `chore/phi-read-guard`; a PR for review; the operator creates `~/.claude/phi-paths.txt` (content
  proposed in the PR).
- **graphify:** a trial with its own bar inside plan-first (30% fewer tokens, no missed call site);
  until then the graph stays outside the repo.
- Disk: about 70 GB free after the Trash was emptied; 51 old frozen builds (11 GB) were moved to the
  Trash afterwards and wait for the next emptying.

**Open:** the guard's masks depend on `--min-baseq` (#374); the SNV tie rule with a confident third
base (#367); Nextflow resources wait for the sweep (branch `feature/nextflow-resources`, local).

**Next (package 2):** #297 and #264 merged, C2 decided; then packages 3→7 (table below; RNA #292 and
the clipped-bases package #212/#177 as the next plan-first trial items), the truth sets and the HPC
gate; then speed (#335; the #150 profile proposes one cache slice per row) and clean-up; #331 for 6.8.0.

## Before — 6.7.0 package 2: the sequence judge integrated, fix round running (2026-10-26)

**Release plan (operator, 2026-10-26).**
- **6.7.0** ships the judge opt-in (`--read-judge sequence`, #304).
- **6.8.0** does one thing: make it the default, meticulously and systematically. The parent issue is #331, with sub-issues:
  - #332 tests and contracts, and every output path;
  - #333 RNA;
  - #334 acceptance and the `--min-baseq` sweep;
  - #335 speed;
  - #336 the HPC gate;
  - #337 the switch-over.
- **6.9.0 (new)** takes SV/fusion genotyping (#322–#327) and retiring the rules judge (#328).
- The 6.6.0 milestone is closed.

**Judge branch** `feature/c46-haplotype-judge`: pushed as a backup, no PR. The integration build is frozen as `plan670/src_c53d`. It has:
- the graph scorer;
- the fix round for long deletions and MNVs;
- the MNV/SNV rule with `MNV_SHARED`;
- the fits-nothing rule (xs) with `UNEXPLAINED_READS` (RJ-29);
- clipped read ends at SNV/MNV rows admitted (RJ-13);
- the name `--read-judge sequence`, with `haplotype` as a deprecated alias;
- a Nextflow `read_judge` parameter (DNA).

Leaving out context items that respell a candidate sequence (`GBCMS_JUDGE_BACKGROUND`) was measured and not adopted: the background stays as is. The rules path is byte-identical to develop on 616 runs.

**Truths, corrected 2026-10-26:**
- **HG002 truth v2c:** BWA alignments rescored end to end from the CIGAR; score with `--truth v2cq20`.
- **Patient oracle v2** (`xdata/xoracle_v2.py`): per-haplotype indices plus an exact DP, and a label needs both.
- **Bars:** count reads decidable at the run's `--min-baseq`; long deletions by breakpoint reads; a class fails only past 0.5 points AND 2 reads; wrong-call bars past 2 extra reads.
- **Scratch scripts** are mirrored in `plan670/sp_tools/`.

**Re-score of `src_c53d`** (v2 and v2c; details on #304):
- **No agreement bar fails on any patient arm:** panel +2.68 pt, ACCESS XS1 +5.61, XS2 +7.88, normals +2.50, WES +4.46, gate +0.66.
- **Gate groups below clinical sign-out:** in all nine, the oracle sides with the judge.
- **Open:**
  - wrong-call bars: gate MNVs +743, delins, gate unique 1 bp insertions other→ALT +114, unique deletions of 50+ bp other→REF;
  - chrX: 56 true-ALT reads lost; SNVs near an indel: 21;
  - true-REF reads called partial at tract clusters and 36 bp duplications;
  - HG002 SNVs in tandem repeats: −40 true-REF reads;
  - deletions of 1 kb+: scaled calls 162 more true-REF reads REF on HG002, while xs keeps 307 (panel) and 78 (gate) more correct calls.

**Fix round 1 (`src_c54a`): none of its four items was a judge bug.**
- **Insertion readability:** the judge already follows RJ-20 as amended on 2026-10-15 (#278): an unreadable insert of the ALT's length inside the window is the ALT, on both paths. The "port" rested on stale reference text, and the operator is re-confirming the rule.
- **HG002 SNVs in tandem repeats:** the −40 reads are ties that only phasing separates. Develop's placement tie-break would make 443 wrong calls against the judge's 2.
- **chr18:12145098:** a truth error, not a judge error. The row is outside the benchmark, and v2c's homozygous shortcut never compares a read with REF.
- **Deletions of 1 kb+:** scaled's 162 "gains" are reads the engine never counts (they start inside the deleted bases). xs stays.

**In flight:**
- **Fix round 2:** the six diagnosed judge bugs, and a measured switch for "a confident third base inside X's span is another allele".
- **Oracle v3:** the patient check, with six fixes.

**Decided 2026-10-24 to 2026-10-26:**
- **Clip admission:** admit. `clean:0` costs 8% of true ALT on patient data to avoid about 1% wrong reads.
- **Fits-nothing:** xs; a refinement for deletions of 1 kb+ is pending.
- **MNV/SNV:** O5 plus `MNV_SHARED`; oracles score containment as the row's ALT.
- **Contexts:** listed rows, the guard background (as is) and found alleles all stay.
- **`--min-baseq`:**
  - it masks bases, never reads (#329); MSK runs at 20;
  - the sweep runs at 0, 10, 20 and 30, chosen per arm by its quality bins;
  - ACCESS is reported apart by collapser: XS1 Marianas, XS2 fgbio;
  - a quality-scaled cost (cap 30 or 40) is adopted only if it wins at every threshold;
  - the below-threshold "floor" cost is dropped.
- **PHI:**
  - tool output goes to the model provider;
  - patient slices are fine for testing, never downstream;
  - cBioPortal files never enter tool output (#330). The only console channel is `~/test/gbcms/harness/cbio/cbio_summary.py`; protected paths live in `~/.claude/protected-paths.txt`.
- **PRs:** the repo disallows auto-merge, so merge with `gh` when the operator asks.
- **Length-only insertion stays the ALT** (RJ-20 as amended on 2026-10-15, #278; re-confirmed 2026-10-26): an insert of the ALT's length inside the window whose bases are all masked is the ALT where no other allele of that length is at the locus.
- **Ties stay depth only:** a read that fits REF and another candidate equally counts in DP, not in RD or AD, as GATK's uninformative read does.
- **HG002 bars, truth v2d (done):** compare homozygous rows with REF; the benchmark BED by variant size; long deletions on anchor or junction-holding reads; count only reads decidable by their own bases. Ties that only phasing can decide go to #340.
- **Both "keep" decisions measured:**
  - length-only inserts: 0 truth-REF reads, 0 contradicting mates;
  - ties as depth: VAF error 0.079, against 0.096 for develop.

**Next (package 2):**
1. Decisions from the two reports.
2. The `--min-baseq` sweep and the scaled-cost option.
3. Speed: at most 2× develop. Candidates: Lancet2's two-tier gap model and k-mer allele discovery.
4. The judge PR to develop, opt-in. Then re-check and close #290, #301, #297, #144, #246 and #264's docs.
5. Then packages 3→7, with P, H and D7 alongside; then G, the freeze and the gate.

**Main checkout:** on develop once this PR merges. It was on 336c07cd, with these memory notes uncommitted.

## Before — 6.7.0 package 2 decided: a universal per-haplotype read judge (2026-10-23)
**Package 1 done.**
- #305 closed: no AD excess after #300. The oracle's 2-mismatch cap and reads off the anchor
  span made it; develop has at most 3 wrong-allele reads in 6,024. What remains (own-allele
  reads left depth only, RD at sites with no REF haplotype) moves to package 2.
- #246 parked into package 2: an SNV row double-counts insertion carriers written through
  the repeat (HG002: 547 such credits at 473 trans pairs; RC none). A prototype (listed
  indels on SNV rows, `plan670/parked_246/`) cut them to 217; its red contract test
  (`test_snv_beside_indel_contract.py`, in the parked patch) is a package 2 acceptance case.

**Package 2 decided (operator, 2026-10-23; record on #304).** One judge for every small-variant
row replaces the size-specific read-judgment rules:
- haplotypes: every context of the other listed rows within read reach, crossed with every
  state of X's site (REF, X, other alleles there, recurring discovered ones);
- scorer: the read whole against each haplotype, ends free, affine edit cost, a base below
  `--min-baseq` costing nothing;
- decision: ALT or REF only by one confident base; ties depth only; no phase credit.

Built in 6.7.0 behind a flag; the default before the freeze only if it passes every arm, a
cost target (within 2x develop) and the HPC gate, else opt-in and the flip in 6.8.0.

**R2 bake-off** (HG002 phased truth; decidable carriers credited, develop -> judge):
#246 pairs SNV 91.9 -> 96.7%, INS 1-9 60 -> 97%; tandem repeats DEL 10-49 74 -> 98%,
INS 50-299 44 -> 96%, INS 300-999 42 -> 96%; SV arm 50 bp-10 kb 96-99%. False ALT equal
or lower except INS 10-49 (20 vs 9). A PairHMM scorer was rejected for this (its repeat gap
model sinks perfect short repeat indels below the margin).

**Next: the engine build** on `feature/c46-haplotype-judge`: design doc, red-first tests, the
Rust judge behind a flag. It must add speed (the prototype is ~300x develop: k-mer triage,
SIMD banded alignment, trimming), mRNA haplotypes for RNA, junction-based REF for long
deletions (RJ-24), the guard's background changes as context rows, and prep-level row
lists for binning invariance; then every local arm, including the IMPACT 50-500 bp events
(ABRA2-written CIGARs, no SV-caller second opinion below ~500 bp).

**After 6.7.0:** genotyping a separate SV file (cBioPortal SV text, iCallSV, SVtorm or VCF)
per breakend junction with fragment evidence, and RNA fusions on mRNA junctions.

**Harness** (`plan670/`, local):
- `r2/`: the `hapjudge` prototype (Rust; `runs/` per arm), `truth.py` (BWA labels against
  HG002's two haplotypes), `truth_haps.py`, `evaluate.py`, `delta_sweep.py`, `SPEC.md`.
- Arms: `giab/c246/` (#246 pairs), `giab/tr/` (GIAB TR v1.0.1 Tier 1), `giab/sv/` (v5.0q
  SVs); the 10-tool harness gained `hg002_c246`.
- Builds: `src_c44k3` (develop's counts), `src_c45c` (the parked #246 prototype).

**Main checkout:** on develop.

## Before — 6.7.0 after #302, #303 and #299 (C43: repeats, siblings, PairHMM)
Merged into develop on 2026-10-23; #294 and #300 closed:
- **#302 (#294, C43j).** RJ-27 amended:
  - the windows read on past the guard's masks to a base that tells the alleles apart;
  - reads placed apart from the event tell a germline change from the ALT's shifted base
    (carried by 3 and 3%, with a binomial one-orientation veto);
  - a shared error decides nothing, and one past the windows may be forgiven;
  - reads placed a unit off are read whole;
  - a call decided past the windows stands only where the other allele, placed anywhere
    on the unmasked alleles, fits the read worse, and such a read stays in the error census;
  - `POSSIBLE_MINORITY_HAPLOTYPE`.
- **#303 (#300, C43k).** A co-annotated sibling contests an exact-carrier ALT read by its
  bases placed whole (a tie is neither row's AD); RJ-5 amended.
- **#299.** PairHMM aligns the read whole, with the haplotype's ends free.

**Measured** (final builds; aggregates only; full numbers in the CHANGELOG and #294's decision record):
- **#294 against develop:**
  - HG002 insertions 96 of 1440 rows (AD +137), small insertions 50 (AD +47), small
    deletions 41 (AD +32), delins 19 (AD +51), deletions of 50 bp or more 0.
  - Panel 8 rows (AD +19), ACCESS 6, WES 9 (AD +13), gate 151 (AD +47), FORTE 1 (RD −1).
  - The past-windows check alone changes REF calls only. HG002: 26 of 27 were wrong or
    unsupported. Local arms: 101 of 101 were ambiguous or ALT by the BWA check.
- **#300:**
  - HG002: 6 rows gain 41 AD. Compound-het arm: Σ|AD − oracle| 1127 → 831.
  - Panel AD −267 (11 rows), gate AD −232 (41 rows). The cluster-aware check finds 556
    removals were a sibling's molecules or ties; 17 of 68 gains are wrong.
- **PairHMM:** no read reaches Phase 3 on any arm, so it changes no count.

**Filed (sub-issues of #276):**
- #301 (C43l): a co-located deletion's reads.
- #304 (C43m): a whole-read haplotype judge. In 6.7.0, decided inside package 2 (operator, 2026-10-23).
- #305 (C43n): AD above the oracle after #300.
- #306 (C43o): the error census's 5% cliff.

**Measurement comments** on #144 (13 of 20 clear carriers lost at two HG002 duplications,
clipped on both sides), #273 (name the ties) and #290 (what remains after #302).

**Audit of the open tickets (2026-10-23):**
- **#173 closed as done:** its RNA part by #217; its DNA parts by #278 (clipped pure-indel
  carriers read and admitted), #254 and RJ-23's other-flank placement.
- **#282 closed as superseded:** #300's decision that a tie is neither row's AD, seen or not,
  replaces Test 3's seen share for every exact-carrier call.
- **#264 narrowed to its documentation.** HG002 small het insertions went from median VAF
  0.429 to 0.500 since #278, and small deletions from 0.455 to 0.500. Long insertions (0.441)
  move to package 2.

**Study page** (private artifact): https://claude.ai/artifact/DGLKH2nuK4N47rfguEcY6Q. It
covers what short reads can tell at three HG002 rows, the field's approaches and the
PairHMM probe. The source is `m294/study_page/`.

**Harness** (`plan670/`, local, PHI):
- Builds kept: `src_c40a5` (the old develop) and `src_c44k3` (develop's counts now).
- The rejected #294 prototype: `m294/prototypes/`.
- Runners: `m294/run_g3*.sh`, `m294/run_c44k*.sh`.
- Checks: `m294/diff.py`, `m294/oracle_changed.py`, `m294/oracle_sibling.py` (against
  every allele of a co-annotated cluster), `m294/phase_reads.py`.
- HG002 per-read truth scripts: `m294/truth_scripts/` (`truth_lib.py`, `changed_rows.py`).
- The HG002 compound-het arm and its oracle: `sib294/hg002/` (`run_ch.sh`, `vs_oracle.py`).


## Before — #285 (C40a) and the Group 1 decisions (2026-10-17 to 2026-10-19)
#289 merged 2026-10-16 (e56ed8e4). Closed: #278, #291, #287 (fixed by #288), #143
(resolved by RJ-26/D2), #280 (measured: the bases rule counts 0 ALT for the 7
collapsed-only ABRA2 events a scan found; no gate row affected), #265 (Phase 3 decides 0
of ~4M read calls on every runnable arm; the release gate covers RC/FORTE probes).
- **#279 merged** (PR #295, 2026-10-18, 23b4ff50); #279 closed with a link.
- **#285 (C40a) on `feature/c40a-run-rejoins-flank`** (worktree c43b, from develop
  23b4ff50; local, not pushed). Decisions on #285 (2026-10-17/18): both alleles; runs
  inside the window; rejoining at the given breakpoint only, exactly; **#296 folded in**
  (an allele's changes checked together against other breakpoints). Commits c0fc4a85
  (rule), 5ba518ae (review 1: wider prep reference, mates merged, tail-first search,
  exact), 099072ca (read-on placement: 12 fit + shift test + 24 within one), 83b35de0
  (review 2: joint breakpoint check over the change cluster touching the window, read-on
  needs all 24 read). Builds `src_c40a0` (develop) .. `src_c40a4` (83b35de0); arms
  `m285/run.sh` (LABELS=), diffs `m285/diff.py A B`, `m285/forte_diff.py A B`.
  Row checks (`scratchpad/c40a/hg002_three.maf`, `r050_one.maf`, r049 rows.maf): r049 61 bp
  AD 0 -> 48; r050 167 bp RD 117 -> 319 (sign-out 352); HG002 78 bp AD 4 (no false ALT);
  HG002 90 bp VAF 0.11 = develop (the truth's phased SNV in a ~90-bp-unit VNTR reads as
  another unit count over the guard's reach: the joint check withholds it; earlier
  builds reached 0.58); HG002 52 bp = develop. **c40a4 arms vs develop (complete):**
  panel 3 rows (r049 61 bp AD 0 -> 48; r050 167 bp RD 117 -> 319 AD 293 -> 284; r088 67 bp
  AD 47 -> 46, a read of its sibling 2 bp right), gate_pi the same 3 of 4,606, across /
  WES / HG002 600 / FORTE 0. Operator weighing A (current: exact check on every change;
  matches GATK's uninformative reads and repeat genotypers' spanning-read rule) vs B
  (singles checked only against a same-length shift: HG002 90 bp 0.58, but another unit
  count in a sample counts ALT as on develop). **Decided 2026-10-19: A stands; fix 1
  added** (9c213e8f: prep records on each 50+ bp deletion the input's substitution rows
  inside its reference, `Variant.listed_neighbours`; a carrier change one lists is a
  neighbour, never another breakpoint; HG002 90 bp: 0.11 deletion-only input, 0.58 with
  the SNV row); **#297 filed** (identical units: reads that cannot see the unit count
  still count ALT). Build `src_c40a5` (9c213e8f): **arms complete** — vs develop the
  panel's 3 rows (r049, r050, r088) and the same 3 of gate_pi's 4,606; across / WES /
  HG002 600 / FORTE 0; vs c40a4 no count change (r096's larger allele no longer named:
  its neighbour is an input row). Diagnostics: three 1,023-bp panel rows now name the
  reads' 1,086-1,118 bp deletions (wider prep reference). Evidence (RJ-24), CHANGELOG
  and a REJ-20261013-001 "revisited in part" note written. Scratch venv
  `scratchpad/venv_c40a`. **Next: push and open the PR (ask first), then #290 + #294.**
- **6.7.0 scope (operator, 2026-10-19): keep the whole milestone in 6.7.0** (no
  production use of a partial release). Order: gate tooling (D9-D12) on HPC (mounts
  back 2026-10-19), count-changing items (Group 1, then the remaining A/B/D items),
  output-only and no-change items in parallel worktrees, then one freeze + gate.
  D12 settings on #275 (nucleo standard-BAM path for IMPACT too; bwa mem -K 1000000 -Y;
  FORTE STAR 2.7.10a GRCh38; ABRA2 targets static BED since uncollapsed_bam_generation
  8e270032 (2024-11-07), dynamic before and for collapsed BAMs — production nucleo
  release to confirm). FORTE's fill-out still calls the C++ gbcms 1.2.5.
- Filed: #294 (the guard masks the only base telling a VNTR unit insertion from REF);
  #296 C40c (sub-issue of #258, 2026-10-18): folded into #285 (operator, 2026-10-18).
- Harness: every runner now traces with COLUMNS=60000 (3000 wrapped alleles > 2.9 kb;
  traces made before 2026-10-16 miss those lines on HG002 pri_ins / pri_del50).
- **Group 1 decided (operator, 2026-10-17):** #285 yes, measure then land; #290 another
  allele (partial) wherever in the repeat; #294 a mask leaving no telling base is not
  applied; #282 Test 3 follows the guard's seen share, after measuring; #292 prototype
  and measure all three options (narrow spare, samtools no-penalty, GATK overhang) then
  decide; #286 closed as measured; #144 re-measure ITD rows on develop, then decide
  admission; #293 after the others. **Order:** merge #295 (done) -> close #279 (done) ->
  #285 (in progress) -> #290 + #294 (carrier repeat handling, one branch) -> #282 (measure first) ->
  #292 (three prototypes, measure) -> #144 (re-measure) -> #293. Each from develop,
  red-first, measured on every arm (`gate_pi/run_c43c.sh` pattern: gate_pi + oracle,
  HG002 three arms + right-junction, across, WES, FORTE). Group 2 (D9-D11 arms, D12,
  HPC gate) when HPC is back.
- **Group 1 walkthrough (2026-10-17), the questions as asked:**
  | # | Question | Evidence | Recommendation |
  |:--|:--|:--|:--|
  | #285 C40a | RJ-24's run clause reads a phased DNP 3-4 bp past a 61-bp deletion's junction as another breakpoint (ALT 49 -> 0, ZERO_ALT) | carriers match the right flank 40+ bp past the run; 0 of 444 non-carriers carry the DNP | a run is another breakpoint only when the bases after it keep mismatching the flank; a run that rejoins it is a neighbour (named); measure on the panel's 62 deletions of 50+ bp, HG002 50+ bp, WES, synthetic |
  | #290 C43f | another length of the repeat a pure insertion lengthens, written upstream outside the windows, keeps REF (RJ-8 separate event); develop alike | HG002: 9 reads at one row; synthetic +15 upstream of a +33 counts REF on both builds | such a read is another allele (partial) wherever in that repeat (HipSTR judges the whole repeat length); measure on HG002 STR arms, panel repeat rows |
  | #294 C43j | the guard masks the only base telling a VNTR unit insertion from REF; the rule cannot judge it (now warned) | HG002 28-bp VNTR insertion, 21 reads to the CIGAR checks | a mask that leaves no base telling the alleles apart is not applied (extends "the given allele's own bases are never masked"); alternative: read on past the masks |
  | #282 C43e | Test 3 (older sibling claim) judges an unseen co-annotated sibling ambiguous; the guard's seen-share rule ignores it | delins test AD 10 via Test 3 alone; MNP component AD 14 unseen vs 10 seen | Test 3 follows the guard's seen share; measure every arm + synthetic at 1-10% sibling share first |
  | #292 C43h | BAQ's junction penalty (-Q20, 5 bases each side) masks bases for reads judged on their spliced reference | review fuzz: 63 of 29,488 extra-indel reads wrong allele (develop 0), 53 under BAQ; samtools BAQ skips spliced reads, GATK clips only short mismatching overhangs | spare the junction penalty in the exact-carrier rule's spliced judgment (narrow; SNV path unchanged); measure FORTE, RNA synthetic, fuzz, BAQ on/off, GTF on/off |
  | #286 C40b | right-clipped carriers ending before a long deletion's windows get no read call | 39 reads at one 172-bp deletion, 6-10 mismatches each, the deletion an exact intron (processed pseudogene / contaminating cDNA pattern); ~1 read/row elsewhere | close as measured (not admitting them is right in practice); no new flag |
  | #144 C7 | clip-borne ITD carriers | after #289 (clips read, RJ-13): right-clipped carriers aligned through the anchor count ALT; left-clipped carriers starting past the anchor are not judged (read admission, as #286) | re-measure on the panel's ITD rows on develop, then decide admission together with #286's guard thinking |
  | #293 C43i | per-read reading flank when an event fills a short exon | microexons 5-16 bp, a handful of fuzz reads; develop's flank test kept | defer to after the count-changing items above (rare) |

## Before — C43a
6.7.0 (tracker #196): C39 (#272) and C40 (#281) merged; C43 #276 (pure indels judged by
their bases) in 6.7.0 with one HPC gate for C39 + C40 + C43.
- **C43a #277 done** on `feature/c43-indels-by-bases` (worktree `.claude/worktrees/c43`,
  scratch venv `scratchpad/venv_c43`), PR to develop: RJ-25 (a read counts for its allele
  only when it tells it from every other allele of that length at the locus; REF alike),
  the grown-event background (RJ-23), components and the seen share, the bases an MNP
  keeps (operator decisions 2026-10-14); masks inside the event's span take the
  background's base only (sixth review). Six adversarial reviews. Final build frozen as
  `plan670/src_c43y` (9085530b): against `src_c40j`, panel 18 rows (AD -22, RD +197),
  normals/ACCESS 9 (RD +347), WES 3 (RD +28), HG002 3 (RD +9), FORTE delins unchanged;
  the gate panel's MNP/delins rows (`plan670/gate_cx`, 235 runs) 52 rows, each
  explained by its reads; synthetic `plan670/c43syn` unchanged since c43s. Follow-up
  #282 (the older sibling claim vs the seen rule). First cut archived on
  `archive/c43-d4-first-cut`.
- **HPC down 2026-10-14 to Monday; everything is local.** `plan670/hpc_kit_670/` holds
  the slices: the gate panel's pure-indel/MNP/delins rows (`slices_indels`, 295 BAMs),
  FORTE RNA at every row (`slices_forte`, 33, mates fetched), #280's ACCESS standard
  BAMs (`slices_std`, 14) and every gate row (`slices_all`, 307, 11 GB). Validated:
  FORTE slices match full-BAM outputs in every column (33/33); the panel arm's 133
  runs are identical on the new slices; the 6.6.0 release on `slices_all` reproduces
  all 73,649 of the gate's recorded non-VCF cells (23 RNA per-transcript lists in
  another order: it differs from HPC's; two local runs agree). The
  local gate: `plan670/gate_local/` (`dmp/`, `forte/` link the slices under the gate's
  BAM paths; the kit's `run_panel.sh` runs as is; `compare_cells.py`).
- Next: #278 (the five decided pure-indel shapes), the C43 routing + census (#276;
  RJ-20's own-inserted-bases check for the run case; take a pure indel's core from the
  trims' union, as `event()` widens it to POS), #279, #280 on the standard slices, #282;
  D12 #275 phases 1-3 (spike-in toolchain local; production BWA/ABRA2 flags from the
  operator); MNP event growth (the HG002 TTTC row) as its own measured decision.
- Shared report (artifact, v2): https://claude.ai/artifact/Chj5ehCfeRr54f99ZSnWRK.
  Harness (local, PHI): `~/test/gbcms/harness/plan670/` (`accept_*.sh`, `diff_builds.py`,
  `diff_reads.py`, `c43_refreach/`, `c43_rna/`, `across/`, `wes/`, `giab/`). Cleanup of
  the C39/C40/C43 `src_*` builds is still to do.

Then: C31 (#212, fragment end from the mate's unclipped 5' end); D12 re-scope (RNA
rules, low-VAF cfDNA, K re-test, per-read confirmation) as a docs PR; production aligner
versions/flags from the operator (IMPACT/ACCESS BWA+ABRA2, FORTE STAR).

### Previous: 6.6.0 release
**6.6.0 is released** (2026-10-08): #252 merged to main (merge commit 67c45989, tree
identical to the gated candidate 09612675), annotated tag `6.6.0`, main back-merged
into develop, develop at `6.7.0-dev.0`. The release workflow publishes PyPI, GHCR, the
docs and the GitHub Release page (now automatic). The docs deploy on main failed at
6.6.0 (the stable step read pyproject's version, dynamic since #229); #256 reads it
from Cargo.toml via `release.py version` and deployed the 6.6.0 docs.

The gate (#155) measured from **6.3.1**, the last release compared on HPC; 6.4.0 and
6.5.0 were untested midpoints, so their merges were checkpoints inside one interval
(operator decision, 2026-10-07). Results are on #252 (aggregates). Local record:
`~/test/gbcms/harness/regression_panel/gate_660/ADJUDICATION.md` (PHI); the HPC kit is
`kit_660/` (local copy beside it; on HPC under the operator's test folder).
- 6.6.0 411/411 runs; 6.3.1 407 (4 mfsd crash on a rejected variant, fixed in 6.4.0 #95).
- 73,649 changed cells attributed over 40 checkpoints, none unattributed, reduction exact.
- Concordance with sign-out 98.4% -> 98.1%; the 19 strata that fell were adjudicated
  read by read: no 6.6.0 defect. Peak memory per task 4.74 -> 0.66 GB (median).
- The origin events (AR 9 bp GGC-repeat deletion, FLT3 2 bp A-run deletion, IMPACT BAM
  SW*211-T): 6.6.0 counts exactly the read census (AR 17/15, FLT3 183/7 REF/ALT); 6.3.1
  gave 167/24 and 249/259 (it credited FLT3's 1 bp deletion carriers). Local record:
  `~/test/gbcms/harness/origin_events/README.md`.
- Lessons kept in the kit's RUNBOOK: run scripts from a Python 3.11 venv (system python3
  is older); the manylinux_2_34 wheels run inside `python:3.11-slim-bookworm` on RHEL 8
  (glibc 2.28); index FORTE's genome.fa in the kit; set aside failed runs' partial MAFs
  before `attribute.py prepare` (#255); peak memory from `sacct` MaxRSS (no GNU time).

Working rules (carried into 6.7.0): measure first, red-first tests, an adversarial
review, real-data acceptance per read on a matrix of data types (gbcms is a
genotyper, not a caller), mount runs one at a time, and community practice as a
floor, not a ceiling. The mskcc-omics-workflows containers and gbcmsrs modules are not
a release step: the operator starts that switch when satisfied it is production-ready.

## Before — the 6.7.0 plan as first drafted (2026-10-08)
Tracker #196 and the 6.7.0 milestone hold the work. From the 6.6.0 gate:
- #253 long delins under the discrimination window (spanning 20+ bp: 59% -> 6%
  agreement with sign-out; short-anchored exact carriers withdrawn by design);
- #254 clipped exact-junction reads of deletions longer than a read;
- #255 `attribute.py prepare` skips runs whose latest attempt failed.
Also deferred: per-locus gap parameters (#244), the sibling shapes measured for #246,
the panel's GIAB and TEMPO arms, and the `build-gtf-cache` removal.

**Plan drafted (2026-10-08), awaiting the operator's decisions 1–8:** `CYCLE_6.7.0_PLAN.md`
on `feature/6.7.0-plan` (not pushed). Measured on the gate panel's delins and 50+ bp
deletion rows, a 193-row germline-het pilot in IMPACT normals, and four surveys; local
harness `~/test/gbcms/harness/plan670/` (PHI). Headlines: one-sided equal-length junction
windows keep VAF unbiased and recover the long-delins carriers (AD +45%, sign-out 0/14 →
9/14); past 50 bases 6.6.0's written counts already match one-sided reading; long
deletions read 4–7% low (clipped ALT, REF needs 1–2 bases); allele-level VAF holds 0.5
at germline hets in repeats, by-base 3–6 points low; Phase 3 decides ≤0.3% of reads
(#244: close). Plan approved 2026-10-08; implementing (D8 #270, H4 #271, C39 next).

### Previous: 6.6.0 release
`release/6.6.0` was cut from develop c01749ab on 2026-10-07: version bump, the cycle
plan removed (private copy in `~/test/gbcms/plans/`), the Docker lock refreshed
(polars 2.0.0). The commit guard learned to admit the checkpoint list (09612675).
Contents: the CHANGELOG's 6.6.0 section (tracker #140).

### Previous: 6.5.0 release
**6.5.0 is released** (2026-09-25): #118 merged to main, bare tag `6.5.0`, and
main back-merged into develop. The release workflow publishes to PyPI, GHCR and
the docs; the GitHub Release page is created by hand (release guide step 9).
Cycle plans live on develop (PHI-free) and are removed on the release branch at
each cut, so they never ship. `CYCLE_6.5.0_PLAN.md` was removed at this cut; a
private copy is kept locally in `~/test/gbcms/plans/`, and the plan is restored in
`.agents/archive/` (2026-10-27).

6.5.0 contents:
- T1 cluster exclusive assignment (#99).
- T2 ASJD-2 markers (#100).
- T3–T5 observability (#102).
- T7 MNP rescue (#101).
- T8 contig naming + merge (#104).
- T6 one BAQ rule across RNA views (#105).
- T10 decomposed twin strand + per-sample flag (#113).
- T12 VCF ↔ MAF representation per vcf2maf / maf2vcf, plus `gbcms convert`
  (#116, closes #110). A breaking output change: see the CHANGELOG.
  - #116 also fixed what verifying the plan against the code found: T1's
    grouping let an SNV between two window-joined deletions join their cluster;
    merge by VCF record dropped later-only rows' coordinates; a MAF deletion at
    Start 1 wrapped u64 in debug builds.

RC check (develop vs the 6.4.0 release, every changed cell attributed; harness
`~/test/gbcms/harness/rc650/`, local only):
- DNA, 28 runs (FLT3 IMPACT, ACCESS duplex+simplex incl. BRCA2, complex-cluster,
  MSI-high): 1030/1060 rows byte-identical; 30 changed = 29 T1 cluster rows + 1
  T3 flag; 0 unexplained. BRCA2 reproduces the T1 record (28/28, 32/32, 21/21 exact; the
  numbers are in `docs/reference/read-judgment.md`, "Evidence behind RJ-5's cluster
  contest", and in `.agents/archive/CYCLE_6.5.0_PLAN.md` § T1 and "Release-candidate
  validation").
- RNA, FORTE truth cohort (33 samples / 94 rows): zero main-count changes; the six
  T2 marker rows and one T6 exon-edge row; 0 unexplained.
- Re-checked with #116's code, and finally on the exact 6.5.0 code (an isolated
  build of develop 851119f3, `~/test/gbcms/harness/t110/real/final_rc.py`):
  byte-identical, DNA 28/28 runs and RNA 33/33.

**Then → 6.6.0.** The plan was `CYCLE_6.6.0_PLAN.md` (#117; removed at the 6.6.0
cut, a private copy in `~/test/gbcms/plans/`; restored in `.agents/archive/`,
2026-10-27). It had 35 tickets, each with a GitHub issue in the **6.6.0 milestone**,
all under the tracking issue **#140**. Grouped work is filed as sub-issues: #92 →
#141–#144, #112 → #145–#147, #133 → #148–#149, #134 → #150–#152, #135 → #153–#154. The
other top-level issues are #106, #111, #114, #119–#139, #155 and #156. Start with the
operator decisions (C2, R1, R2, I1, I3, I4, S1/S2), then the count-affecting tickets,
each measured first.

Release comparison: the HPC run was not done before the 6.5.0 tag. It became the
6.6.0 release gate, on the coverage-driven regression panel (D5, #155) instead
of the hand-picked 56 samples. The selection harness is local
(`~/test/gbcms/harness/regression_panel/`, PHI) and the operator carries its
output to HPC. If a comparison feeds VCF input and compares MAF output by
`Start_Position`, key it on `vcf_pos`/`vcf_ref`/`vcf_alt` instead. Optional: a
head-to-head against C++ GBCMS 1.2.4/1.2.5 (on HPC).

### Previous: code-review remediation
Working the code-review remediation plan (`CODE_REVIEW_IMPLEMENTATION_PLAN.md`)
ticket by ticket, one PR each, with review-before/after discipline and real-data
validation on MSK cfDNA-duplex (b37) and STAR/FORTE RNA (GRCh38) samples.

**M1 (count correctness) — COMPLETE & merged:** CR-1, CR-3, CR-2, CR-4 (+#29 Docker
CI). pysam-cross-checked (ALT 571/571 exact).

**M2 (statistical integrity) — COMPLETE & merged:** CR-5 (closed-form LLR, exact
small-N KS, no scipy), HI-10, HI-11 (BH-FDR `mfsd_qval_alt_ref`), ME-8 (ASJD BH
padding), ME-9 (classify only on a valid KS test; `MIN_FOR_KS` stays 5), ME-10 (NaN
enrichment disambiguation), ME-11 (isinf guard).

**M3 (RNA correctness) — COMPLETE & merged (#34, #35, #36):** LO-12 (NH integer
widths), HI-8 (intron-discounted fragment size), LO-9 (GTF diagnostics), ME-6
(`normalize_contig` M/MT), HI-7 (populate `gene_strand` — the keystone), LO-10
(unstranded→None), HI-9 (strand-aware splice motifs), ME-7 (dUTP-folded
STRAND_DISCORDANT), LO-11 (base-aware editing). Validated end-to-end on a real
reverse-stranded RNA sample; dUTP sense/antisense split matched samtools 2/2.

**M4 (alignment robustness) — COMPLETE & merged:** LO-15 (shared `MIN_USABLE_BASES`),
HI-3 (WFA off-target global edit distance + length-aware threshold), HI-4/HI-5/ME-5
(PairHMM numerics), ME-4 (haplotype-parity collision: `warn!` + `NON_DISCRIMINATING_LOCUS`
flag, #40). Defensive — byte-identical counts on real cfDNA.

**M1–M4 audit + follow-ups — COMPLETE & merged:** cross-checked the plan against
the code (4-agent sweep). Closed the real gaps — HI-2 + HI-6 (#41), MIN_FOR_KS coupling
+ dead tooling (#42), DX-1 label sweep (#43), test/doc gaps + BH-family DRY (#44),
prep-time empty-allele rejection (#45), large-deletion binned↔legacy parity gate (#46),
as-built plan-deviation notes (#47).

**ME-7 fully resolved (RNA strandedness) — merged:** dynamic `--strandedness`
(reverse/forward/unstranded, #48) and per-fragment ASJD junction dedup (#50) — both
data-driven from the real FORTE BAM. ME-7 is now *implemented*, not a deviation.

**LO-2:** the legacy `count_bam` parity oracle is feature-gated (`legacy-parity`, default
on) out of the shipped wheel.

**M5 — mostly shipped, re-scoped on real-data measurement.** The tickets were measured on
a real deep cfDNA panel + RNA sample (counting is already ~84% parallel-efficient; the
cohort runs as N concurrent 4-core Nextflow processes, so the *node* — memory, GTF
re-parse ×N — is the constraint, not the single run). The three items with real cohort ROI
are merged: **LO-14** (hard `--threads` budget, #53), **PF-1** (output-aware mFSD gating
for per-process memory, #54), and **M5a** (GTF index cache + `build-gtf-cache` pre-warm +
automatic Nextflow wiring; ~9s → ~0.05s per sample, #55). The rest were **dropped as
low-ROI/liabilities**: ME-13 (0% re-fetch measured), PF-3 (decode threads oversubscribe
under fan-out), PF-4 (moot at 1 sample/process). See the plan's §"M5 — empirical scoping".

### Previous: M6 (hygiene & contracts)
**M6 (Hygiene & contracts) — COMPLETE.** All M6 tickets landed: HI-1 (exit non-zero on
sample failure; empty variant set still exits 0), ME-1 (sub/mono-nuc reach VCF), ME-2
(`|` transcript delimiter), ME-12 (fragment-consensus relabel; #64), LO-1 (single `_rs`
stub + `count_bam` signature; #65), LO-2 + DX-1 (earlier), and the LO-4/5/6/7/8/13
documentation sweep (#65). CI now runs `cargo test` + clippy (both feature configs).
Out of band this session: contig-mismatch reconcile + warn (silent zero-count bug, #63)
and a synthetic DNA→MAF end-to-end test (#62).

**All six milestones (M1–M6) are now complete and merged**, except the explicitly
optional/deferred M5 leftovers below.

Remaining (all optional):
1. **M5 leftovers:** **PF-2** (bin cost-sort — niche; cfDNA has no long-pole),
   **LO-3** (document the bin-span soft floor, don't cap — doc only), and **M5b** (deep-bin
   fetch reduction — the only remaining cfDNA lever, parity-sensitive; not started).
2. **RNA LO polish not in M6 scope:** LO-9/10/11/12 landed in M3; no open RNA LO items.

## Open follow-ups (tracked, not lost)
- ✅ BAM-level binned↔legacy parity gate, incl. large deletions — **done (#46)**.
- ✅ Prep-time empty-allele validation (loud, once-per-variant) — **done (#45)**.
- ✅ DX-1 source label sweep — **done (#43)**; standing rule prevents reintroduction.
- ✅ LO-2: feature-gate the legacy `count_bam` parity oracle out of the shipped wheel
  — **done** (default `legacy-parity` feature; release builds `--no-default-features`).
- Accepted plan deviations (CR-5 mean-LLR, ME-9 thresholds) are documented in
  `CODE_REVIEW_IMPLEMENTATION_PLAN.md` § "Accepted deviations" with promotion targets —
  pick up only if a consumer needs them. (ME-7 is now implemented, not a deviation.)

## Key decisions
- Stats stay in **Rust** (KS/LLR/Fisher in `mfsd.rs`/`shared/stats.rs`); **no scipy**
  dependency — exact KS is a self-contained Rust DP, validated against baked
  SciPy reference constants.
- Binning invariance replaces the legacy `count_bam` parity oracle (T1 #170,
  2026-10-01): a second engine sharing the classifier never caught a classification
  bug; counts must not depend on bin geometry, and the read census checks
  classification.
- Tests kept minimal/high-signal (each is a maintenance contract); fixes that reduce
  duplication are preferred over adding code.
- Source comments/logs explain what/why/how — **never** ticket labels (`CR-`/`HI-`/
  `ME-`/`P4c`/…); that context lives in the commit message. Rule in
  `.agents/rules/code-quality.md`; existing labels swept under DX-1.
