# #335 phase 3: the judge's fill, edge walk and per-read work

Status: draft for the operator, 2026-12-13 · base develop 6d280102 (#335 phase 2 merged) · exact speed-ups
only (the rule of 2026-11-14: every output field of every row and the whole `--verbose` log stay identical on
every set) · memory `speed-floor` · sources: the floor batch pf101 and the profile pf103
(`335-floor-pf101.md` §6 and §7), and a read-only survey of the code at 6d280102 (Opus, 2026-12-13; its cited
lines were checked)

## 1. Why

After phase 2 the judge is above 1.5 times the C++ tool in three floor cells. Each needs a cut in the judge's
time beyond the rules path: ACCESS 20,000 × 1 57%, IMPACT 20,000 × 1 29%, ACCESS 5,000 × 9 23%. On ACCESS
20,000 × 1 the judge's cycles are 20.5 times the rules path's, and they sit in a few functions (pf103):

| Share of the judge's cycles | Part |
|--:|:--|
| 38.75% | the fill, `graph::run_from` |
| 23.8% | the edge walk, `touches_edge` (9.04%) with `sources` (14.74%; the traceback also calls it) |
| 9.5% | memory allocation (libc; the rules path 0.9%) |
| 11.5% | the band `Graph::reading` 4.51%, `traceback` 3.67%, the copy check `Lane::scan` 3.32% |
| 2.3% | aux-tag reads, `bam_aux_next` and `bam_aux_get` (the rules path 0.00%) |

## 2. What runs for each read and row (develop 6d280102)

- `score_states` calls `score_once`, which calls `decided_states` (`decide.rs:629`, `:667`), once for each
  read and row; a read on a masked zone runs a second time (`:633`).
- Most production rows are SNVs, so most calls have 4 states: REF, ALT and the two other bases. For each state:
  one band (shared between states through S3c), one fill, the edge walk whenever the score is at or above the
  floor (`graph.rs:2114`; nearly every state), and the copy check when the score is not 0. Every state is then
  traced back (`decide.rs:677-683`).
- S3c's prefix sharing makes about 2.5 full fills per read and row. A band holds about 33 rows a column
  (`BAND_SLACK` 16, `score.rs:29`).
- `read_view` reads the YO, AS and XS tags (`shared/bam_utils.rs:512-517`) and NM (`decide.rs:1401`) for every
  record at every row. Each read scans the tag block from its start.
- **K's estimate does not hold.** `335-phase2.md` §3 put K at about 2% "after C": C was to leave about 13% of
  the scoring. C as built runs only on narrow bands widened past the slack, and on this cell it settles almost
  nothing (pf97: S3b 0.992 of the judge's CPU). K's "without C" figure (a 30% to 50% cut of the fill) is the
  one that applies: 12% to 19% of the judge's cycles today.

## 3. Options

Each option is its own build and PR, so each gain is its own. The bounds are upper bounds on ACCESS
20,000 × 1, in % of the judge's cycles; the gains overlap, so they do not add.

| # | Option | What changes | Why every output stays the same | Bound | Risk | Days |
|:--|:--|:--|:--|--:|:--|--:|
| E1 | the edge flag in the fill | each cell keeps 2 × value + an edge bit; the bit is set off the band's interior and carried by max; the walk goes | the maximum of encoded values is the maximum value with the OR of the tying sources' bits, which is the walk's closure; every reader compares values with the bit removed | 16% | low to moderate | 2-3 |
| K1 | a dispatched AVX2 fill | a second copy of `run_from` built for AVX2 and chosen at run time when the CPU has it; F as a log-step prefix maximum | integer add, max and compare only; max is associative, so every cell, end and snapshot is the same | 12-19% | low | 1-3 |
| W+T | lighter sources and tracebacks | keep the last cell's sources; find the first tying predecessor in the diagonal's pass; trace back only the states whose paths are read (`decide.rs:516`, `:567`, `:650-655`) | the same values, fewer reads of them; an untraced path is one no reader asks for | 6% after E1 | low | 1 |
| A | less per-read allocation, tags once | reuse the scratch vectors, a pool for band vectors, a pre-sized `visited`; decode YO, AS, XS and NM once per record in the bin's read cache | capacities change, values do not; a tag is a pure function of the record | 8% | low | 2 |
| D | fewer state runs (later) | the other-base states only on demand (§3.7 of phase 2), or K2 (one read's states in SIMD lanes) | to be proved per reader (`decide.rs:394`, `:498`, `:553`) | 16-29% | high | 4-10 |

Tests for each, beyond the 18-arm gate (`batch680/gate335.py`) and the existing oracle against
`run_reference`:
- E1: the flag equals `touches_edge` on random graphs, reads and bands (repeats, masked ends, bubbles, barred
  copies, S3c's start and snapshot chains); every value with the bit removed equals today's; the doubled value
  and `NEG` stay in range for the longest read.
- K1: the AVX2 copy against the scalar one, cell for cell, on the same random inputs; both run in CI on x86.
- W+T: every reader of a path still gets one; the `--verbose` log is identical.
- A: tests that count bytes (for example `graph.rs:2513`) are existing expectations; any change to one comes
  to the operator first (AGENTS.md).

**The sum.** E1, K1, W+T and A are at most about 49% of the judge's cycles, about 52% of its extra time; a
realistic total is 25% to 35%. That can bring IMPACT 20,000 × 1 (29%) and ACCESS 5,000 × 9 (23%) under 1.5
if their profiles look like this one. ACCESS 20,000 × 1 (57%) needs D as well, or it comes back to the
operator under the 1.5 bound.

**G1, added 2026-12-13** (`335-hybrid.md` §7): where a read's own gapless diagonal scores 0, or −4 with no
exact copy of the read elsewhere on the haplotype, the gap cost (−7 or less) proves it the optimum, so that
state needs no fill, sources, edge walk or traceback (about 66% of the cycles in pf103, for the pairs it
covers). Its reach (the share of read and state pairs it covers) is measured before any build; it may come
before E1 and K1, which it makes smaller.

*Reach bar, fixed 2026-12-13 before the count* (a local Python model of the scorer on the batch680 sets'
slices; aggregates only): G1 goes to a design if, on the tier and across sets, at least half of the read
and row pairs have every state covered (then the read needs no fill at that row). Below a quarter, G1 is
dropped. Between, a profile decides. The model's limits: it scores two gapless diagonals (the read's start
and its end), the states are REF and ALT (and the other two bases at an SNV row) with no found allele and
no in-cis graph, the copy check is not modelled, and reads come by aligned position.

*Reach, counted 2026-12-13* (`plan670/hybrid/g1_reach.py 60 60 300`: up to 60 runs a set, 60 rows a run, 300
reads a row; the rows of batch680's `g335_s3cmg_judge` arm):

| Set | Rows | Read and row pairs | Every state covered: all rows | SNV | MNV | INS | DEL | delins | Read and state pairs covered |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| tier, DNA panels | 1,467 | 430,609 | **69.7%** | 87.1% | 6.4% | 32.2% | 15.1% | 5.4% | 84.5% |
| across, ACCESS | 298 | 80,489 | **47.7%** | 92.8% | 4.9% | 24.7% | 7.4% | 6.9% | 79.1% |
| wes (indel rows only) | 65 | 11,532 | 5.7% | – | – | 9.0% | 5.9% | 3.0% | 45.8% |
| hg002 (indel rows only) | 420 | 18,226 | 17.3% | – | – | 16.0% | 20.6% | 12.2% | 49.1% |

By the bar: tier is above half, and across is between a quarter and a half. So a profile decides. The across
sample holds 47% SNV rows, fewer than production rows (about 90% SNVs); the bar is kept as fixed. At SNV
rows, 87% to 93% of reads need no fill for any state. At an indel row, a read that spans the event fits one
state on a gapless diagonal and needs a gap against the other, so G1 skips only the state it fits there; a
skip per state covers 79% to 85% of the read and state pairs in tier and across.

*The engine's own count on HG002* (decided 2026-12-13, option (a): build g1m = 6d280102 +
`plan670/patches/src_g1m/g1m.diff`, a counter under `GBCMS_JUDGE_G1_MEASURE=1` in `graph.rs::decided_states`
that only observes; output byte-identical with it on and off; cargo test and clippy 0). The read's own path is
its aligned positions mapped onto the step-0 band's graph bases; a break in it makes the state not eligible.

| HG002 set | States at step 0 | Covered at 0 | Covered at −4 | Prediction held | Fill and edge time where it held |
|:--|--:|--:|--:|--:|--:|
| `pri` (priority indel sites) | 72,523 | 24,859 | 3,973 | 37.7% | 26.8% |
| `c246` (adjacent pairs) | 212,887 | 38,789 | 45,552 | 36.3% | 33.6% |

1. **At 0 the proof holds:** the fill scored 0 for every covered state, and every one stood at step 0.
2. **At −4 the proof is not complete.** In a state's graph, another listed row's length-changing allele is a
   path, not a gap, so the read can change diagonal at no cost: 1,334 states in `c246` (9 in `pri`) scored 0
   in the fill (1,287 through an insertion allele). Also, 5,500 states covered at −4 did not stand because the
   floor is 0 where the read's reach holds a repeat (`stand_floor`), and 303 failed the copy check.
3. **So G1 at −4 needs more checks:** no other row's allele in the read's reach (or a check that no exact
   route goes through one), the floor at or below −4, and the copy check run as today.
4. The own path costs 5% to 7% of the fill and edge time it would replace. These HG002 sets are indel sites;
   pf104 counts the floor kit's cells, which are mostly random positions.

*The profile on the floor kit* (pf104, 2026-12-13: build g1m on pf101's judge lines of the 20,000 rows × 1 BAM
cells, 4 threads, one repeat; the MAFs equal pf101's, 0 of 20,000 rows differing in each cell; the times are
thread time with the counter's clocks, not a timing result):

| Cell | States at step 0 | Covered at 0 | Covered at −4 | Prediction held | Fill and edge time where it held | Own path, of fill and edge | −4 states the fill beat | −4 states that did not stand |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| ACCESS 20,000 × 1 | 19,065,486 | 29.6% | 58.1% | 86.2% | **86.6%** | 9.3% | 2,233 (0.02%) | 2.5% |
| IMPACT 20,000 × 1 | 12,328,654 | 29.4% | 57.5% | 85.9% | **86.1%** | 9.7% | 1,405 (0.02%) | 1.7% |

1. **The profile favours G1.** In pf103 (the same cell and code) the fill and the edge walk were about 62% of
   the judge's cycles. If G1 skips the 86% of that time where its prediction held, less the own path's 9%,
   about 48% of the judge's cycles go: near the 57% cut ACCESS 20,000 × 1 needs, and above IMPACT 20,000 × 1's
   29%. This is an estimate from the counter, not a timing.
2. **At 0 the proof held again:** no fill beat a covered 0, and 4 of 5.6 million such states touched the
   band's edge (ACCESS), so the engine ran a wider step for them. G1 must keep that edge rule (or prove it
   cannot fire on a straight own path).
3. **At −4, the same two gaps as HG002,** at 0.02% and about 2%: a free route through another row's
   length-changing allele, and the floor of 0 in repeats. A design closes both before it skips a fill (the
   checks of item 3 above); how much reach those checks cost is not counted yet.

The design, with its review, is `335-g1.md` (2026-12-13): G1 builds the cells at the level the own path
proves, so the free route, the floor in repeats and the edge at 0 need no refusal. The review showed that the
48% above assumes the cells cost nothing; the design times them first (about 30% if they cost a third of the
fill). The timing (2026-12-13, `335-g1.md` §9): on the panels G1 is slower than the fill once the gate
and the traceback over the sets count, so G1 stops; E1 is next.
E1 (`335-e1.md`) is merged into develop (PR #466, d5160d4a, 2026-12-14): exact on the 18-arm gate, the
judge's own CPU 12.5% lower on HPC (x86), 8.7% higher on one local arm64 set (accepted as a platform effect,
E-e). Next in the order (P1 (a), each against the commit before it): W+T against d5160d4a, then A against
W+T's merge (or against d5160d4a if W+T does not merge).

## 4. Decisions for the operator

**Decided 2026-12-13:** P1 (a), P2 (a) and P3 as written below. K1 is allowed as run-time dispatch: the wheel
keeps its baseline, the AVX2 copy runs only on a CPU that has AVX2, and the scalar copy stays and is tested
cell for cell against it. Added the same day: measure how often the judge and the rules path differ on plain
SNV rows, and research a hybrid by variant type (the rules path for some rows, the judge for the rest). The
hybrid changes counts, so it follows the decision protocol on its own page, `335-hybrid.md`. H1 and H2 were
rejected on 2026-12-13 (`335-hybrid.md` §9): every row stays on the judge.

- **P1: the order.** (a) Recommended: E1 first; then W+T and A; each measured on HPC against the commit
  before it (pf97's kind), DNA and RNA arms (phase 2 §3.9); then the floor again (pf101's kind; run as pf121,
  `335-floor-pf121.md`, 2026-12-19). K1 goes in
  this order after A if P2 allows it. Before A and K1, one profile with call graphs (`perf record -g`) and
  `perf annotate` of `run_from` on the same cell, to find who allocates and whether the fill is already
  vectorised: pf103's job with a call graph added. (b) Another order.
- **P2: K1 under the Out list.** `335-exact-speedups.md` puts "a CPU target above the wheel's baseline" out. K1
  keeps the wheel's baseline and picks an AVX2 copy at run time, integer only. (a) Allowed as run-time
  dispatch with the scalar copy kept and tested cell for cell against it. (b) It stays out.
- **P3: D (fewer state runs).** Not now: it is the high-risk part. It is weighed after the floor is measured
  again; its readers need proofs first. Sized on the engine after phase 3 (pf123, 2026-12-20,
  `335-floor-pf121.md` §7): a ceiling of about 32% of the judge's run on ACCESS 20,000 × 1, under the 37% that
  1.5 needs there. The rest is sized in that plan's §8 (about 12% at most). Counted (pf124, 2026-12-20, that
  plan's §9): D reaches about 27% (1.73); a read's verdict needs the other-base states in 0.04% of fresh
  scorings, only for OTHER and depth calls.

## 5. Not known yet

- Whether `run_from` is vectorised on x86 (no `perf annotate` yet).
- Who calls the allocator (pf103 has no call graph).
- How `sources` splits between the edge walk and the traceback.
- The profiles of IMPACT 20,000 × 1 and ACCESS 5,000 × 9.
- Whether a two-set certificate was ever timed (a form of D).
- mimalloc (S1b) stays dropped until the exit crash in CONTINUITY's "Left" is explained; S1b's crash had
  the same rate.
