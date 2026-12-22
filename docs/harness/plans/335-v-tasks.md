# V (Part A of `335-v.md`) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or
> superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Settle a strict SNV scoring from one bit-parallel scan, before any state's programme runs. Every
count, call, diagnostic and `--verbose` line stays the same.

**Architecture:** A new module `graph/scan.rs` holds V's walk, ported from the harness tree d5t v8 without its
timers and counters. A new `score_first` in `decide.rs` runs V on a read's first scoring at a plain SNV site.
Where V settles, it writes the read's `Scored` from the winner's one path, and `decided_over` does not run.
Everywhere else `score_once` runs as today.

**Tech Stack:** Rust (`rust/src/counting/judge/`); u64 bit-parallel lanes, const generic width W of 1 to 4
words; cargo tests; pytest through the maturin build.

**Spec:** `docs/harness/plans/335-v.md` (§2 the class, §3 the proof V1 to V6, §4 Part A). Source to port:
`~/test/gbcms/harness/d5t/src/rust/src/counting/judge/graph.rs` at d5t v8 (commit add07ff), lines 2525 to 3196.

## Global Constraints

- Exact: no count, call, diagnostic, `--verbose` line or error may change (`335-v.md`, status line).
- Portable code only: no hand-written CPU-specific instructions (memory `speed-floor`, 2026-12-17).
- Never edit an existing test's expectation without first telling the operator what it asserted, why it is
  wrong, and the evidence, then waiting (AGENTS.md). An existing test that fails is a decision point.
- Every new counting test asserts `dp >= rd + ad`, `dpf >= rdf + adf`, `rd == rd_fwd + rd_rev`, `ad == ad_fwd + ad_rev`.
- Builds per the `rust-python-ffi` skill: from the worktree root, `VIRTUAL_ENV` set to
  `~/test/gbcms/harness/plan670/wt/venv`, `CONDA_PREFIX` unset, then the `.so` freshness check.
- No ticket labels in code or logs (`.agents/rules/code-quality.md`).
- Local first: no push until the HPC checks pass. A commit is made on the operator's word.
- Memory at most 2 times develop's peak; no arm of 5 s or more over 3% slower in CPU (memory `speed-floor`).
- Baseline (develop 868c15eb, 2026-12-21): clippy 0; cargo test 649 passed, 2 ignored; pytest 3,678 passed,
  11 xfailed. Develop's engine is C1's (no engine commit since 409d3ef8), frozen as `plan670/src_c1`.

## Review Focus

1. **A base that is not A, C, G, T or N** (an IUPAC code or a lowercase base in the graph; such a byte in the
   read): the engine treats only `N` as a wild base (`score.rs:41`). d5t's scan matched every such graph
   byte, and every such read byte, as any base. Task 1's base rule, its oracle's draws, Task 3's IUPAC case.
2. **Production read lengths and paths off the narrow band:** cores of 65 to 256 bases (2 to 4 words), and a
   read placed more than 16 bases from its exact path. d5t's oracle drew cores of at most 60 bases and shifts
   of at most 4. Task 1's long draws, with a minimum per word count and per `in_band` value.
3. **The buffer kept per thread, reused by a shorter read after a longer one:** the lanes must not keep bits
   of the earlier read. Task 1, `v_reused_buffer_gives_a_fresh_scan`.
4. **A core of more than 256 bases (W over 4):** V must not run, and the programme decides. Task 3.
5. **The SNV at the read's first or last confident base** (the lead and tail ties). Task 3's two tie cases.

---

### Task 1: V's scan in `graph/scan.rs`, held to the programme by the oracle

**Files:**
- Create: `rust/src/counting/judge/graph/scan.rs`
- Modify: `rust/src/counting/judge/graph.rs` (`mod scan;` beside `mod cert;` at line 26; `Kin::first` at line
  499 to `pub(super)`; the tests in `mod tests`, beside `reach_score`, `random_graph`, `random_read_of`)
- Modify: `.agents/rules/architecture.md` (the module map, under `graph/`: `scan.rs`, "V: a read's verdict
  from exact scans, before any state's programme")

**Interfaces:**
- Produces, in `graph::scan`, re-exported as `pub(crate) use scan::{v_derive, v_scan, VScan};`:
  - `pub(crate) struct VScan { why: u8, flank: bool, hit: [bool; 2], other: bool, winner_paths: u32,
    loser_paths: u32, lead: bool, tail: bool, deep: bool, in_band: bool, path: Vec<u32> }`, every field
    `pub(crate)`. `why`: 0 scanned; 1 no confident base or held to copies; 2 a core of more than 256 bases;
    3 the graphs' shapes differ; 4 their reaches differ. d5t's `nodes`, `ns` and `range` are dropped.
  - `impl VScan { pub(crate) fn settles(&self) -> bool }`: `why == 0 && deep && winner_paths == 1 &&
    loser_paths == 1 && !lead && !tail && !flank && in_band` (d5t's `d5_v`, reason 0).
  - `impl VScan { pub(crate) fn winner(&self) -> usize }`: 0 where `hit[0]`, else 1.
  - `pub(crate) fn v_scan(gs: [&Graph; 4], kins: [Option<Kin>; 3], read: &GraphRead) -> VScan`; `kins` are
    states 1 to 3's `share.kin`.
  - `pub(crate) fn v_derive(g: &Graph, path: &[u32], score: i32) -> (GraphPath, PathSteps)`
  - Test only: `pub(crate) fn v_scan_ref(gs: [&Graph; 4], read: &GraphRead) -> VScan`.
  - **The base rule** (`substitution_cost`, `score.rs:41`, byte for byte): a read base and a graph base match
    where either is `N` or the two bytes are equal. So `BASE_CODE` gives `A`, `C`, `G`, `T` (uppercase only)
    codes 0 to 3, `N` code 4 (any), and every other byte code 5, whose mask holds only the read's `N`
    positions. The read's masks: `A`, `C`, `G`, `T` each their own; an `N` in every mask. A read whose core
    holds any other byte is not scanned (`why` 1). The lane for the other bases (`mu`) and `v_back`'s matches
    use code 5's mask the same way.
- Consumes from `graph`: `bands`, `GraphBand::reading`, `Kin::{first, bands_alike}`, `Graph::{len, preds,
  in_reach, range, segment_of, reach_of}`, `GraphPath`, `PathSteps`, `Step::At`.

- [x] **Step 1: Write the failing oracle test** `v_the_scan_rebuilds_the_programmes_paths_wherever_it_settles`,
  ported from d5t v8's test of that name (graph.rs:4411), with the asserts on `v.settles()` added. Its draws:
  - d5t's draws (graphs of up to 90 bases and 7 rows, reads of up to 60 bases, shifts of −4 to 4);
  - long draws, a third of the cases: graphs of 300 to 400 bases, reads of 65 to 256 bases (cores of 2, 3
    and 4 words), shifts of −40 to 40, and `free_shift` drawn from 0 to 8;
  - in every graph, about 1 base in 40 drawn from `RYMKSWBDHVacgtn`; in about 1 read in 50, one core base
    drawn from `RY=` (Review Focus 1).

  Its asserts:
  - the lean scan's fields equal `v_scan_ref`'s;
  - `v.hit[k] == (reach_score(gs[k]) == 0)` for k 0 and 1;
  - `!v.other` implies `reach_score` of states 2 and 3 is −4 or less;
  - where `v.settles()`: the decided scores of the winner and the loser are 0 and −4; for each of them,
    `kept_path_steps` gives `Some` steps, and its `score`, `rows`, `copy`, `reach` and steps equal `v_derive`'s;
  - 80,000 cases; at the end, settled cases of more than 300 for each word count 1 to 4, and more than 300
    cases with `in_band` false.

  d5t's tests at graph.rs:4474, 4501 and 4529 are not ported: they test D1's own scans (Part B).
- [x] **Step 2: Write the failing band test** `v_each_later_band_holds_the_narrow_bands_rows` (V2). For 20,000
  random graphs and reads, with `(trim, halves) = bands(g, read)`: at each read base, the rows of
  `GraphBand::reading(g, read, Some(halves[0]), trim)` lie within those of `GraphBand::reading(g, read,
  Some(halves[1]), trim)`, and those lie within the rows of `GraphBand::reading(g, read, None, trim)`.
- [x] **Step 3: Write the failing reuse test** `v_reused_buffer_gives_a_fresh_scan` (Review Focus 1): scan a
  read of 200 bases, then one of 40, on one thread. The second scan's fields equal those of the 40-base read
  scanned on a new thread (`std::thread::spawn`).
- [x] **Step 4: Run them to see them fail.** Run: `cd rust && cargo test --release v_ -- --nocapture`.
  Expected: compile errors (no `v_scan`, `v_derive`, `VScan`).
- [x] **Step 5: Port the scan into `scan.rs`.** From d5t v8: `VScan`, `v_scan`, `reach_bounds`, `v_lane`,
  `v_lean`, `v_back`, `v_step`, `v_bit`, `v_derive`, `V_BUF`, `V_LANES`; under `#[cfg(test)]`, `v_scan_ref`,
  `v_w_ref`, `v_back_ref` and `d5_same_shape` (as `same_shape`). Replace d5t's `D5_CODE` and its read masks
  with the base rule above, in the lean scan and the reference scan both (each was written from the same
  wrong rule, so they agreed with each other). Drop the `clock` parameter and every timer. Keep each comment
  that gives a reason.
- [x] **Step 6: Run the tests.** Run: `cd rust && cargo test --release v_ -- --nocapture`. Expected: all passed.
- [x] **Step 7: Run the module map tests.** From the worktree root: `~/test/gbcms/harness/plan670/wt/venv/bin/python
  -m pytest tests/test_agent_harness_contract.py -q`. Expected: all passed.

### Task 2: V in the first scoring, the same with V off and on

**Files:**
- Modify: `rust/src/counting/judge/haplotypes.rs` (`impl Site`: `v_strict`)
- Modify: `rust/src/counting/judge/decide.rs` (`score_first`; `score_states` at line 620; the test)
- Modify: `rust/src/counting/judge/graph.rs` (the test switches, in the `#[cfg(test)] thread_local!` block with
  `EARLY_STOP_OFF` at line 2244)

**Interfaces:**
- Consumes: Task 1's `v_scan`, `v_derive`, `VScan::{settles, winner}`.
- Produces:
  - `impl Site { pub(crate) fn v_strict(&self, graphs: &[StateGraph]) -> bool }`. True where: `graphs.len()
    == 4`; the classes are REF, ALT, OTHER, OTHER; X is an SNV (`rows[0]`'s REF and ALT one base each); states
    2 and 3 each have a row at X's position with X's REF, a one-base ALT, and `listed_row(r).is_none()`; and
    `self.own_gap == OwnGapRule::Tie`. No allocation. The clauses on states 2 and 3 are d5t's `d5_kinds` and
    `d5_site_kind` (kind 1), d5t `haplotypes.rs:2486-2513`, the class pf127 and pf128 measured.
  - `fn score_first(site: &Site, gr: &graph::GraphRead, wss: &mut [Workspace]) -> Scored` (private, in
    `decide.rs`). V runs where all hold: `gr.lies_in.is_none()`; `!log::log_enabled!(log::Level::Trace)`;
    `!fits_measure()`; `site.v_strict(site.first_graphs())`; and, under `cfg(test)`, `V_OFF` false. V ignores
    `UNTRACED`: `untraced_for_tests` runs only inside `score_once`, after a programme. Where `settles()`, it
    returns the `Scored` of `335-v.md` §2, `best` indexed by class: `best[graphs[w].class as usize] =
    Some((0, w))`, `best[graphs[l].class as usize] = Some((-4, l))`, OTHER's `None` (ALT's class is 0 and REF's
    1, `decide.rs:369`, while REF is state 0 and ALT state 1). States w and l's `rows`, `copies`, `reach` and
    `steps` come from `v_derive` on their own graphs; states 2 and 3 get empty, 0, `(i64::MAX, i64::MIN)`,
    `None`; `halves` is the narrow half for all four; `over` `None`, `over_kept` false, `lies_in` `None`.
    Otherwise it returns `score_once(site.first_graphs(), gr, wss)`.
  - `score_states` calls `score_first` where it now calls `score_once(site.first_graphs(), ..)`. `score_once`
    does not change, and neither do the tests that call it.
  - Test switches in `graph`: `pub(crate) static V_OFF: Cell<bool>` and `pub(crate) static V_SETTLED:
    Cell<usize>`, raised with `graph::V_SETTLED.with(|c| c.set(c.get() + 1))` under `cfg(test)` where V
    settles (`graph::tally` is private).
  - `335-v.md` §2 and §4 say the Site build sets one flag. `v_strict` is asked per scoring instead: a test sets
    `own_gap` after the build (`mod.rs:1477`), and a check per scoring needs no new field. Change both lines of
    `335-v.md` to match.

- [x] **Step 1: Write the failing test** `v_changes_no_call_and_no_value_a_call_reads` in `decide.rs`'s
  `mod tests`, on the pattern of `the_certificate_changes_no_score_band_path_step_or_call` (line 2420): the
  same random sites (`need_case`, `built`), seed `0x5eed_7a01`, 200 cases, once with `V_OFF` false and once
  true. Per read, record whether V settled (from `V_SETTLED` around one `score_states` call in the V-on run)
  and compare:
  - both verdicts (`judge(&site, read, 20, ask_anchor)` for `ask_anchor` false and true): in full where V did
    not settle; where it settled, with `best[2]` and `fits` left out, and `best[2]` asserted `None` with V on
    and `Some(s)` with `s <= -4` with V off (`335-v.md` §2, the two values that differ);
  - `score_states`' `best` for the REF and ALT classes, and states 0 and 1's `rows`, `copies`, `reach`, `steps`;
  - where V did not settle, also OTHER's `best`, states 2 and 3's values, `halves` and `heap_bytes()`.
  - Assert every pair equal, `V_SETTLED > 500` with V on, and 0 with it off.
- [x] **Step 2: Run it to see it fail.** Run: `cd rust && cargo test --release v_changes_no_call -- --nocapture`.
  Expected: compile error (no `V_OFF`).
- [x] **Step 3: Implement `Site::v_strict`, the switches, `score_first`, and the call in `score_states`.**
- [x] **Step 4: Run it.** Expected: 1 passed.
- [x] **Step 5: Run every Rust test.** Run: `cd rust && cargo test --release > <log> 2>&1; echo rc=$?`, then read
  the result lines. Expected: rc 0. Four existing tests count work that V now skips, and are watched:
  `written > 1_000_000` (`decide.rs:2377`); `a_state_no_call_is_examined_on_needs_no_path`, `states > 500`
  (`decide.rs:2416`; it also compares whole verdicts across its modes, which agree, as V runs in each);
  `decided > 20_000` (`decide.rs:2458`); `sent > 40` (`decide.rs:2512`). An existing test that fails is a
  decision point: record its name, what it asserts and the counts before and after, and stop for the
  operator. Change neither its setup nor its expectation first.

### Task 3: One constructed site for each condition

**Files:**
- Modify: `rust/src/counting/judge/decide.rs` (`mod tests`), with the site builder of `haplotypes.rs`'s tests
  (`site(contig, target, listed, l)`, line 4243) and their read makers.

**Interfaces:**
- Consumes: Task 2's `V_OFF`, `V_SETTLED`, `score_states`, `judge`.

- [x] **Step 1: Write the test** `v_settles_only_where_its_conditions_hold`: a table of cases. Each case builds
  a site and one read, and asserts (a) whether V settles (`V_SETTLED` read before and after one `judge` call
  only, since `judge` runs `score_states` itself), and (b) that the verdict and the values of Task 2's
  compare equal those with V off, as Task 2 leaves them out.

  | Case | V settles |
  |:--|:--|
  | the worked example (`335-v.md` §3): 100 bases spelling REF at an A>G SNV, one place | yes |
  | the same read spelling ALT | yes |
  | a lead tie: the SNV at the read's first confident base | no |
  | a tail tie: the SNV at its last confident base | no |
  | a low-quality base at one end (a base outside the core) | no |
  | a read of one base (a core of one confident base) | no |
  | the read twice in a repeat (the winner with two exact paths) | no |
  | the loser with two paths of one mismatch | no |
  | the winner's path off the narrow band (the read's aligned positions 20 bases from its exact place) | no |
  | the read spelling an other base at the SNV | no |
  | a masked base at the SNV | no |
  | an N in the reference window under the read | either: only (b) is asserted |
  | an IUPAC code (`R`) in the reference window under the read, the read's base there `A` | no |
  | a read of 300 confident bases (a core over 256) | no |
  | an MNV row (the site is not strict) | no |

  A read held to copies is not a case: an SNV site never lays its graphs by copy (copies come only from a long
  insertion's mirror, `haplotypes.rs:3268-3288`), so `score_first`'s `lies_in` check is a guard no site here
  reaches. Where a case reaches counts, assert the four invariants (Global Constraints).
- [x] **Step 2: Run it.** Run: `cd rust && cargo test --release v_settles_only -- --nocapture`. Expected: 1
  passed. A case whose settle differs from the table is checked against the proof before the table changes.

### Task 4: The gate, the review, the commit

- [x] **Step 1: The whole `qa-check` gate** (the skill), each exit code read in a step of its own: ruff, CI's
  black, mypy, clippy (`-D warnings`, after `rustup update stable`), cargo test, `cargo test --release
  judge::graph` (as CI's release step runs it: the oracle's long draws run only in optimised builds), the
  maturin build with the freshness check, pytest. Expected: every rc 0; cargo test 649 plus the new tests;
  pytest 3,678 passed.
- [x] **Step 2: The 18-arm gate** (`~/test/gbcms/harness/plan670/batch680/gate335.py`) against `src_c1`: freeze
  this tree as `src_v1` (`git archive` of the commit to be, its own venv, warmed), then every field of every
  arm, both bin-geometry checks, and the whole `--verbose` logs. Expected: 0 differences.
- [x] **Step 3: Review.** The `code-review` skill at `high` on the branch diff; then one new reviewer
  (`ecc:rust-reviewer`, model Opus) given `335-v.md` §3 and the diff, asked to break each of V1 to V6 against
  the code. Fix or answer each finding; after any fix, Steps 1 and 2 run again.
- [x] **Step 4: Commit, on the operator's word.** Stage explicit paths: `335-v.md`, `335-v-tasks.md`,
  `335-d.md`, `335-phase3.md`, `335-floor-pf121.md`, `420-cycle-order.md`, `CONTINUITY.md`, `scan.rs`,
  `graph.rs`, `decide.rs`, `haplotypes.rs`, `architecture.md`. Message:
  `perf(judge): settle a strict SNV read from exact scans before any state runs`.
- After the final review (2026-12-21): a follow-up commit holds a test-only lint fix (clippy 1.99, in the oracle
  helper) and the docs. The engine does not change, so Step 2 stands; Step 1 runs again on the follow-up tree.

### Task 5: Local timing on every arm (the 3% rule)

Run 2026-12-21, 18:29 to 23:33 (`plan670/perf/v1/time_v1b`). The session ended during the last run (HG002 SV,
develop's build, repeat 2); that run was done again alone (`time_finish.sh`). The bar is met: 0 failed runs; no
arm of 5 s or more over 1.03 in CPU; every pair's MAF rows the same (110 pairs). The logs differ only in the
run's own lines (the command and output paths, and the build label: develop's build prints its commit, V's
frozen copy has none), as in every earlier timing run; the 18-arm gate (Task 4) holds the logs equal. The
results are in `335-floor-pf121.md` §13.

- [x] **Step 1:** Copy `plan670/perf/s3b/time_all.sh` to `plan670/perf/v1/time_all.sh`, with the builds `c1` and
  `v1`. It runs the judge path on its `QUICK` arms, the default path on its `RULES` arms (their SNV rows beside a
  listed indel go to the judge), and the production-like arms (`ARMS=prodlike/arms_prod.tsv`): 3 repeats, each
  run alone with both lane slots, the order turned round each repeat. The judge refuses RNA today
  (`cli.py:796`), so the RNA arms run on the default path as a control.
- [x] **Step 2: Run it as a tracked background task**, then read the summary. **Bar:** no arm of 5 s or more over
  1.03 in CPU; every pair's MAF rows and logs equal. An arm over the bar goes to the operator by name.

### Task 6: HPC (pf116's kind) and the record

- [x] **Step 1:** Build `v1` on HPC from the staged tree (the kit's build job, pinned as for `o335c1`). Run the 8
  DNA cells with develop's build and V's in one task: the rules path, then the judge; 4 repeats, the order
  turned round; 4 CPUs, `--exclusive`. Compare the MAFs against `o335c1`. Each HPC command as
  `docs/harness/measurement-harness.md` gives it; ledger rows with real times.
- [x] **Step 2: Bar:** every MAF the same; no cell of 5 s or more above 1.03 on either path; peak memory at most
  2 times. Expected: the floor cell's judge about 0.63 to 0.65 of develop's.
- [ ] **Step 3:** Write the result into `335-v.md` §9, `335-floor-pf121.md` and `CONTINUITY.md`; then R1
  (`335-v.md` §5).
