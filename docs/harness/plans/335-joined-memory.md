# #335: time and memory beside a long insertion and on joined lists

Status: decided 2026-12-30 (section 11); part one built, all six gates passed (section 9); part two not built: its trial
is 4 to 7% slower on ordinary lists on x86 (section 6) · base develop 1d005dc8 (#487 merged) · parent
`406-joined-lists.md` §5 (the step and its bars, decided 2026-12-25) · an exact speed-up only: no count, call,
diagnostic, log line or error may change · memory `speed-floor` (x86 decides)
New count conditions: 0 · Builds: 6 throwaway copies (`harness/r3/mem335/build1` to `build6`, never merged) · HPC batches:
1 (pf142 and pf143, 2026-12-30: gate 6 and the trial)

**In short.** Beside a long listed insertion, the judge lays the masks' zone once per set of nearby length changes:
up to 64 copies. Each read's scoring fills and stores every copy in full. That is where the memory goes: 3.1 GB at the
worst public site. Most of the filled columns repeat an earlier copy's.
**Part one:** a column that repeats an earlier copy's is not filled and not stored; it points at the first one. A
throwaway copy of the engine does this today: the same counts, and 3.1 GB becomes 0.5 GB. **Part two** (one scoring
for equal graphs) helps another case, the joined list, and is smaller than we thought: at most 2.8 times less work at
the worst place, not 5.2. It gets a trial of its own before any decision to build it.

## 1. The class

- **The work:** the same column of the scoring table is filled again for each copy of the masks' zone (part one), and
  the same read is scored again on the same graph for each row near it (part two).
- **The principle:** `335-exact-speedups.md` §1: remove repeated work, never change what a read is called.
- **Invariants:** 1 (binning: nothing is shared between bins or threads), 2 (the quality gate is before the scoring,
  not touched), 7 (no call changes).
- **The bars, decided 2026-12-25:** every count equal on every set; memory at 6 changes at most 2 times that at none;
  no arm more than 3% slower. `ZONE_MAX_ALTS` stays 64.

## 2. What was measured (2026-12-30, this Mac, one thread)

**Where the memory is.** HG002, the 22.7 kb insertion with 4 made-up 1-base deletions beside it (48 copies):

| What is held | Size |
|:--|--:|
| The scoring tables of one read (167 million cells; every copy at once) | 3,910 MB of address space |
| The graphs of one site build | 47 MB |
| The graphs with no copies | 0.8 MB |

So freeing memory more often does not help: the peak is inside one read's scoring. The site build is the larger part
of the time too: 30 s with the copies, 1.4 s without (the read-need test scores every read on all copies).

**How it grows, and what the trial copy does.** Peak memory in MB as nearby changes are added. Every trial run writes
the same count rows as develop (44 runs, the harder list below included, compared by a hash of the output):

| Insertion | Engine | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | Most against none |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 83 bases | develop | 68 | 75 | 77 | 81 | 97 | 120 | 161 | past the cap | 2.4 |
| | trial | 76 | 79 | 84 | 85 | 91 | 106 | 122 | past the cap | **1.6** |
| 147 bases | develop | 111 | 110 | 112 | 139 | 151 | 197 | 280 | 459 | 4.1 |
| | trial | 118 | 121 | 122 | 124 | 143 | 146 | 160 | 191 | **1.6** |
| 401 bases | develop | 84 | 83 | 86 | 84 | 107 | 130 | 172 | 259 | 3.1 |
| | trial | 92 | 92 | 93 | 93 | 105 | 106 | 121 | 148 | **1.6** |
| 22.7 kb | develop | 644 | | 1,539 | | 3,137 | | 569, past the cap | | 4.9 |
| | trial | 345 | | 374 | | 526 | | 576, past the cap | | **1.7** |

The trial also holds the measuring code (about 8 MB). The site's own list adds up to 3 length changes, so the cap is
passed at 6 or 7; past it the masks are laid once.

**A harder list.** The lists of 24 December (`420-cycle-order.md`, "Growth": 487 MB at 401 bases, 4.0 GB at 22.7 kb)
are not kept. The deletions above start 8 bases from the insertion, and only some of them move a mask: 16 copies at the
401-base insertion with 6. With the first deletion 26 bases away all 6 do, and both sites reach 64 copies:

| Insertion | Engine | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7, past the cap | Most against none |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 147 bases | develop | 113 | 116 | 139 | 157 | 182 | 254 | 405 | 133 | 3.6 |
| | trial | 117 | 124 | 125 | 133 | 131 | 147 | 176 | 142 | **1.5** |
| 401 bases | develop | 84 | 86 | 103 | 111 | 150 | 210 | 412 | 100 | 4.9 |
| | trial | 95 | 92 | 94 | 99 | 108 | 122 | 152 | 106 | **1.6** |

The 22.7 kb site reached 48 copies at most in our lists, so its 3.1 GB is not the bound: with 64 it was 4.0 GB in December.

**The real build** (the same lists, one run each, counts equal to develop's in every run; peak MB at 0, 3 and 6 changes):

| Insertion | First deletion 8 bases away: develop | Built | 26 bases away: develop | Built |
|:--|:--|:--|:--|:--|
| 83 bases | 78, 91, 167 | 81, 85, 122 | 77, 90, 153 | 80, 82, 114 |
| 147 bases | 117, 146, 291 | 124, 125, 156 | 121, 159, 413 | 119, 133, 176 |
| 401 bases | 92, 95, 181 | 91, 91, 123 | 92, 119, 433 | 93, 99, 145 |

So 6 changes take 1.3 to 1.6 times the memory of none (develop: 2.0 to 4.7). The bar of 2 times is met. At the 22.7 kb
insertion: 343 MB at none, 527 MB at 4 changes (develop 3.1 GB). There the harder list is past the cap from 4 changes
on; past it no copies are laid, and memory is about 60 MB for each listed row, a line, in develop and here alike.

**The look for a repeat has a cost.** It is paid at every column of a graph with copies, and lost where nothing repeats
(2 copies, a wide band). On made-up graphs in a test build the reviewer saw the shared fill take 1.1 to 1.9 times the
plain one's time at 2 copies, and 0.5 to 0.8 times at 64. On whole runs, CPU of the same build with the sharing on,
against off (`cost.py`; taken in turn, one run at a time, 10 each, medians; the Mac was not idle):

| Insertion | 1 change | 2 | 3 | 6 | With lone places skipped: 1, 2, 3, 6 |
|:--|--:|--:|--:|--:|:--|
| 83 bases | 0.99 | 0.98 | 0.96 | 1.00 | 1.00, 0.98, 0.99, 0.98 |
| 147 bases | 0.99 | 0.94 | 0.96 | 0.76 | 0.99, 0.94, 0.97, 0.77 |
| 401 bases | 1.00 | 1.01 | 0.99 | 0.93 | 0.99, 1.01, 0.99, 0.91 |

So no whole run is slower beyond the clock's step (0.01 s of 0.4 to 2.2 s). "Lone places skipped" makes no look at a
place that holds one base. It gains nothing here, so the build leaves it out; it is the first thing to add if gate 3's
times on x86 show a cost.

**The logs.** Eight runs with `--verbose` (both sides of the cap, all four sites) write the same lines as develop,
source line numbers apart (`verb.py`).

**The whole public list.** HG002's `sv` list, 4 threads: the 13,472 output rows are the same as develop's in every byte
(comment lines apart). CPU 1,566 → 1,480 s and peak memory 2.5 → 2.1 GB, one run each on a busy machine.

**The control.** The trial with its sharing turned off goes back to develop's memory, so the gain is the sharing's:

| Insertion, changes | Sharing off | Sharing on |
|:--|--:|--:|
| 147 bases, 7 | 474 MB, 2.6 s | 191 MB, 2.0 s |
| 401 bases, 7 | 266 MB, 1.0 s | 148 MB, 0.9 s |
| 22.7 kb, 0 | 651 MB, 29 s | 345 MB, 26 s |
| 22.7 kb, 4 | 3,144 MB, 79 s | 526 MB, 50 s |

The times are single runs with another job on the machine: read them as a direction, not as the speed gate.

**How much repeats.** Of the cells filled on graphs with copies, those that no earlier copy holds alike:

| Insertion, changes | Filled, million cells | New | Less work |
|:--|--:|--:|--:|
| 83 bases, 6 | 13 | 5 | 2.5 times |
| 147 bases, 7 (the site build) | 142 | 46 | 3.1 times |
| 401 bases, 7 | 45 | 13 | 3.4 times |
| 22.7 kb, 4 (the site build) | 9,832 | 393 | 25 times |

**On our own data the copies do not occur.** At the eight crowded places of our joined lists (one BAM each) no site
lays the masks by copy, and none of the 861 own-list runs did beside a change (`406-joined-lists.md` §5). Of the
13,463 HG002 `sv` site builds, 57 did (`420-cycle-order.md`, Stage 3). Part one is a guard against a rare site taking
gigabytes, not a general speed-up.

**The joined list's time is part two's.** There the scorings repeat from row to row. Counted by the scorings really
made (`own_again.py`, one BAM a place):

| Place | Rows | Scorings | First ones | Their cells, million | First ones | Less work (cells) |
|:--|--:|--:|--:|--:|--:|--:|
| the 25 insertions | 30 | 321,024 | 96,512 | 17,528 | 6,340 | 2.8 times |
| the other seven | 3 to 54 | 2,282 to 79,415 | 2,254 to 64,801 | 79 to 3,809 | 78 to 3,223 | 1.0 to 1.5 times |

`406-joined-lists.md` §5 said 5.2 times at the first place. That counted graphs; this counts what each read is scored
on, by its cells (the scorings themselves are 3.3 times fewer: the repeated ones are the smaller). The growth with the
insertions stays steeper than a line: from 12 to 25 insertions the work grows 4.7 times today, and 3.7 times with each
scoring made once.

## 3. Options for the doubling

| | What | Memory | Time | Why (not) |
|:--|:--|:--|:--|:--|
| **a** | **A repeated column is taken, not filled or stored** | **at most 1.7 times, measured** | **less, measured** | **One mechanism for both. The walk back reads the same values** |
| b | One copy's cells at a time; fill the best copy again for its path | lowest (counted: 23 to 47 times fewer cells) | as today | The path taken among equal copies would need a rule of its own, and the time still doubles |
| c | Leave out the inserted bases no read reaches from the anchor | helps at 22.7 kb only | the same | Nothing for insertions of 83 to 401 bases; needs a proof about long gaps |
| d | Merge the copies whose masks are equal | less | less | Not exact: copies with equal masks still hold different changes, and merged they allow paths no copy has |
| e | A lower cap | less | less | Decided against 2026-12-25: past the cap a call can change |

Recommended: **a**.

## 4. Part one: the change

All in `rust/src/counting/judge/graph.rs` and `graph/cert.rs`. A graph with no copies keeps today's code, with one test
per run. A graph with copies that is not laid out in order keeps the cell-by-cell programme, as today.

1. **The places** (`GraphBuilder::finish`, `:172`). For a graph with copies, each base gets a place number. Bases
   share one where they stand for the same base of the same row (or the same reference coordinate), have the same
   letter (a masked base is its own letter), and their neighbours before and after do too. Stored once per graph,
   4 bytes a base.
2. **The fill** (`fill`, `:1025`), a second form for graphs with copies. Base by base, before a column is filled: if an
   earlier base at the same place holds the same rows, and each base before it has the same column as its counterpart,
   the column is taken. Else it is filled at the end of the store, then compared with the columns kept at that place;
   if one is equal in every value and flag, the new one is dropped and that one taken. So copies that part and come
   back together share again. The new form is built into both copies of the fill, plain and AVX2 (`run_from` `:963`);
   the trial has the plain one only.
3. **The best ends.** Each kept column keeps its best total and the rows that reach it. A taken column adds those rows
   under its own base, in base order.
4. **The certificate** (`cert.rs:193`) does the same with its bit sets.
5. **The readers.** The walks ask the band where a cell lies (`GraphBand::cell`, `band.off`). After a run on a graph
   with copies, the workspace keeps a band of its own with the run's places of the columns. It is **per workspace**: states
   laid out alike share one band today (`:2592`), and their columns lie at different places. The readers, all of them:
   the start copy in `fill` `:1065`, `sources_in` `:1356`, `sources_in_at` `:1373`, `sources_at` `:1406`, `edge_walk` `:1572`,
   `path` `:2827`, `on_every_best_path` `:2870`, `always_on` `:2895`, `traceback` `:2965`, `traceback_in` `:3042`,
   `kept_traceback` `:804`; `pool_bytes` `:715` counts the band. In tests: `sources` `:1389`, `touches_edge` `:1433`,
   `same_certificate` `:4820`. `edge_walk`'s marks (one per cell of every copy today) become a map keyed by **base and
   row**, not by the kept cell: two bases that share a column can have different edge rows in the certificate, whose sets
   hold no edge flag.
6. **Columns from another state** (`run_from`'s `start`, the snapshot). A graph with copies takes none and gives none.
   Two states share only where their copies are the same (`layout_until` `:383` and `frame_alike` `:409` compare
   `copy_sets`), so both are on the new fill or neither is. This holds only if the new fill is chosen by the copies and
   the order alone, never by the letters ("some place repeats"). The trial's times include the loss.
7. **The budget.** `Workspace::heap_bytes` `:790` and `Graph::heap_bytes` `:322` count the new lists.

The trial leaves out what the build must do well: it numbers the places with a slow hash map, copies the whole band
after each run where its list of places is enough, and reads an environment switch.

## 5. Why every count stays the same

1. A column is a function of the read, the base's letter, its rows, its neighbours' rows (for the edge flag) and the
   columns before it. The operations are maximums, additions and ORs, so the order of the bases before it does not
   matter to its values. Equal inputs give an equal column. The edge flag also depends on the rows and the bar of the
   bases *after* a column. They are alike by construction: two bases share a place only where their neighbours, before
   and after, are alike one by one, each in the base's own copy, in none, or in the same other copy.
2. A column that is compared equal is equal: every value of A, E and F, with its flag, and its best ends.
3. By 1 and 2, each cell read through the kept band holds the value that today's table holds there. The score, its
   ends in order, the edge flag and so the band that decides are today's.
4. The walk back asks for values by base and row, and takes the bases before a base in the graph's order. The graph is
   not changed, so the path, its copy and its rows are today's.

## 6. Part two: one scoring for equal graphs (a trial first)

It amends the decision of 2026-12-25 (one step, two exact parts): the trial, its bar and the choice to drop part two are
new, and they are the operator's to accept (section 11).

**The idea.** Rows near each other are judged on the same reads and mostly the same alleles. A small store per thread
keeps, per graph and read, the score, the band and (once traced) the path; the next row takes them.

**Before any build,** the trial must name (rule of 2026-12-02): the check's cost on a row that finds nothing, the cost
of a failed check, and every reader of a stored result. It must also settle what makes two graphs equal: rows have
different windows, so the graphs differ at their ends, where no read of both reaches. The count in section 2 compares
a hash of the graph in the read's reach; it is a count, not a proof that the result can be taken.

**Proposed bar for keeping it:** at least 2 times less CPU at the crowded place in the trial, and no other arm more
than 3% slower. The limit measured in section 2 is 2.8 times, so it can fail. If it fails, the joined list's time is
recorded as a known limit: 27 s a BAM (median) where 25 insertions share a place, 0.4 s on a sample's own list.

**The trial, 2026-12-30** (a throwaway copy, `harness/r3/mem335/store`, never merged; against part one; this Mac, one
run at a time). The key is a hash of the read, from its first base, and of the graph's bases in the read's reach. The
store keeps two generations of 8 MB a thread and drops the older one. It does not serve graphs with copies.

| Check | Result |
|:--|:--|
| Every repeat at the 8 crowded places scored again and compared with the stored result | 729,790 repeats, 0 wrong |
| Counts on our own lists and HG002 (385 runs) | 0 rows different |
| The place with 25 insertions, 3 BAMs, 3 repeats | 2.30, 2.31 and 2.47 times less CPU: bar one met |
| The other seven places | 1.00 to 1.34 times less |
| Ordinary lists, 19 arms, 148 runs | no arm of 5 s or more over 1.02 (IMPACT, 20,000 rows); one short arm at 1.04 (0.6 s): bar two met here, not on x86 |
| Peak memory, ordinary lists | at most 1.5 times (143 to 217 MB), at most 123 MB more; HG002 `sv` 2.25 to 2.62 GB |

Three things the trial taught:

- A path stored by the graph's base numbers was wrong 3 times in 46,167: two graphs that are equal in the read's reach
  can number their bases differently. It is stored by position within the reach.
- The keys cost about 0.5% of the CPU at the crowded place. A state that takes its score from the store gives no first
  columns to the states laid out like it, and about 8,400 paths there are scored again for lack of a stored one.
- The timed arm "WES, 80 times over" is the same 3 rows 80 times, so its 17 times is no gain and is left out.

**The trial on x86, 2026-12-30: bar two is not met, so part two is not built** (section 11's rule; 4 repeats, 4 threads,
medians; 0 rows different in every comparison with develop):

| Judge, against part one | CPU, part one | Trial |
|:--|--:|--:|
| The place with 25 insertions, 3 BAMs | 74.3 s | 2.45 times less: bar one met |
| All 24 joined pairs | 130.8 s | 1.63 times less |
| ACCESS lists of 1,000, 5,000 and 20,000 rows, and 5,000 on 9 BAMs | 19.5 to 376 s | 1.066, 1.054, 1.069, 1.056 |
| IMPACT lists of 1,000, 5,000 and 20,000 rows, and 5,000 on 10 BAMs | 12.3 to 474 s | 1.004, 1.044, 1.062, 1.040 |
| The made-up list of 105 rows close together | 31.5 s | 1.060 |
| HG002 `sv`, tandem repeats, c246 | 18.5 to 2,178 s | 0.973, 0.968, 1.008 |

- It is not noise: on the four ACCESS lists every one of the 16 repeats is slower, by 3 to 8%.
- The plan was to use the store only where another listed row lies within the read's reach, so a lone row pays nothing.
  That does not meet the bar either: in the made-up list every row has a neighbour within 6 bases, and it is 6% slower.
- Why x86 pays more than arm64 is not known; no profile was taken.
- **Known limit:** the joined list's time stays: 27 s a BAM (median, this Mac) where 25 insertions share a place, 0.4 s on
  a sample's own list.
- Not tried: the store only where many length changes share a place. It needs a new trial and a new decision.

## 7. Effects

| Place | Effect |
|:--|:--|
| Every count, flag, diagnostic and column; mFSD; the observations export; MNP rescue; merge | unchanged: no score, path or call changes |
| Both read loops, the per-transcript counts and ASJD | unchanged: they read the judge's verdicts |
| The default path | unchanged, except the time and memory of rows it hands to the judge |
| `--verbose` and `--trace` | the same lines |
| Docs for users, Nextflow, the CLI, the type stub | none |
| The developer docs | the page that describes the fill, if one names it; the changelog, one line |

**Data types:** masks by copy need a listed insertion longer than a read can span with its windows, beside a listed
length change. Our own lists (IMPACT, ACCESS, WES) showed none. Each type still runs in the gate, as the control that
nothing moves.

## 8. Faults this could bring, and the tests

| Fault | What catches it |
|:--|:--|
| A taken column is not the one the fill would give | One new test: random graphs laid as the judge lays them (one zone by copy), reads, bands and barred copies; every cell with its flag, score, ends in order, band and path against the plain fill, and the cells against the cell-by-cell programme |
| The kept places land in a band that other states share | The same test runs several states together |
| The edge search mixes two bases that share a column | The same test compares the edge search over the certificate and over the programme's cells |
| The AVX2 copy differs, or is not the new fill | The same test runs both copies of the fill on x86 (CI) and compares them cell for cell |
| The certificate takes a wrong column | The first new test, with the certificate on |
| The memory doubles again | One new test, a count and not a time: beside an insertion the read cannot span, the kept cells at 6 changes are at most 2 times those at none; beside one it spans, at most a third of the copies' cells |
| A state takes columns from a run whose columns lie elsewhere | The existing `a_sites_states_decide_alike_with_their_frame_roots_band_first_columns_and_copy_check`, `a_taking_state_carries_its_sources_edge_flag_from_the_snapshot` and `many_states_at_one_site_decide_alike_and_their_lookups_read_fewer_entries` (the review planted this fault: these three fail) |

Two new test functions. No existing test's expectation changes. **One test's helper must change, and the
operator is told first:** `the_certificate_is_the_programme_at_its_level_on_random_graphs_reads_and_bands` compares the
certificate's cells with the fill's. Its helper `same_certificate` looks them up through the run's own band, which no
longer says where a graph with copies keeps its columns, so it fails on the trial and passes with the sharing off. It
will look them up through the kept band. What it asserts stays.

## 9. Gates

1. The two tests fail first (the second on develop's code; the first with a planted wrong column).
2. The whole `qa-check` gate.
3. Both growth tables of section 2 again on the final build: at most 2 times at 6 changes, every output and every
   `--verbose` line the same. **And the time at 1, 2, 3 and 6 changes, solo, against develop: at most 3% more.** Our own
   data never reach the copies, so gates 5 and 6 cannot see this cost.
4. The 18-arm gate against develop's build: 0 differences in every field and every `--verbose` line, both
   bin-geometry checks included.
5. Local solo timing: no arm of 5 s or more over 3% slower.
6. HPC, x86 (after the operator's login): the DNA cells of the speed kit, 4 repeats, against develop's engine, and the
   growth tables with their times. x86 decides.

**Results of part one, 2026-12-30** (this Mac, develop 1d005dc8 against a8c4abf7):

| Gate | Result |
|:--|:--|
| 1. Tests first | both failed first; 21 planted faults, each found by a test |
| 2. `qa-check` | passed: Python 3,748, Rust 667 |
| 3. Growth | at 6 changes 1.3 to 1.6 times the memory of none; counts equal at every point; the `--verbose` lines equal in 7 runs |
| 3. Time beside an insertion, solo, 11 each | new against develop at 0, 1, 2, 3, 6 changes: 83 bases 1.00, 0.96, 1.00, 1.00, 0.95; 147 bases 0.97, 0.98, 0.96, 0.91, 0.74; 401 bases 1.00, 1.00, 0.97, 0.97, 0.87 |
| 4. 18 arms | 3,520 runs, 0 rows different; 317,146 log lines, 0 different; both bin-geometry checks equal |
| 5. Solo timing, 29 arms, 220 runs | no arm slower in CPU. The nine arms of 5 s or more: 0.94 to 1.00 (table below); the MAF rows and the log lines equal in all 110 pairs |
| 6. x86, 1,175 runs with the trial's | no list of 5 s or more over 1.02 (1.03 allowed); 0 rows different; the engine's tests pass there (668 in release, 667 in debug); table below |

| Arm of 5 s or more (4 threads) | CPU, develop | New against develop | Peak MB, develop and new |
|:--|--:|--:|--:|
| HG002 `sv`, the whole list | 1,457 s | 0.96 | 3,370, 2,248 |
| HG002 tandem repeats | 55.7 s | 0.94 | 545, 486 |
| HG002 insertions | 20.8 s | 0.99 | 289, 277 |
| WES, one list 80 times over | 15.8 s | 1.00 | 93, 94 |
| HG002 c246 | 12.1 s | 0.99 | 278, 275 |
| HG002, all kinds | 10.1 s | 0.99 | 172, 191 |
| IMPACT, 20,000 rows | 8.6 s | 1.00 | 502, 502 |
| IMPACT panel | 7.0 s | 0.98 | 163, 163 |
| HG002 long deletions | 5.5 s | 0.99 | 160, 163 |

| x86 (4 threads, medians of 2 to 4) | CPU, develop | New against develop | Peak MB, develop and new |
|:--|--:|--:|--:|
| The 8 production-like DNA lists, judge, summed | 1,406 s | 1.004 (0.990 to 1.008) | at most 1.15 times (2,230, 2,560) |
| The same lists, default path, summed | 396 s | 1.003 (0.972 to 1.019) | at most 1.08 times (604, 654) |
| 24 joined pairs, judge, summed | 129.6 s | 1.009 | at most 1.03 times |
| The made-up list of 105 rows close together, judge | 30.9 s | 1.017 | 100, 103 |
| HG002 `sv`, the whole list, judge | 2,278 s | 0.956 | 2,738, 2,102 |
| HG002 tandem repeats, judge | 87.0 s | 0.958 | 522, 436 |
| HG002 c246, judge | 18.5 s | 0.999 | 282, 269 |
| Beside the 22.7 kb insertion, 0, 3 and 4 changes | 45.2, 138.6, 117.5 s | 0.845, 0.498, 0.655 | 3,174, 507 at 4 |
| Beside 83, 147 and 401 bases, 0 to 6 changes | 0.4 to 3.3 s | 0.74 to 1.008 | 421, 176 at 147 bases, 6 changes |

On x86 the memory at the most changes is 1.35 to 1.53 times that at none (develop 2.1 to 6.2).

In 5 of the 110 pairs (this Mac) the log lines come in another order; develop's own repeats do the same on those two lists (4 threads).

**Time, mine:** the code and tests under an hour; gates 2 and 3 about 15 minutes; gate 4 about 2.5 hours and gate 5
about 2 hours 45 minutes (R3's times, on a quiet machine); gate 6 one to two hours after the login.

## 10. What this cannot see

- **No sample of ours reaches the copies**, so the evidence for part one is HG002's list with made-up changes added.
- **The cost of a long insertion itself stays.** Every row within reach of the 22.7 kb insertion scores each read on
  all of its bases: 26 to 60 s for 4 to 10 rows, and 345 MB with no made-up change. That is another class (the band
  widens by the insertion's length); a ticket if a real list ever holds one.
- **The graphs still hold every copy** (47 MB a build at the worst site). The cap bounds it, and the bar is met without
  changing it.
- **The x86 lists** hold no RNA sample. RNA was timed on this Mac only, on the default path (gate 5).

## 11. Decided

- 2026-12-30: part one is built now. Part two gets a trial on a throwaway copy after it, and is built only if the trial
  saves at least 2 times at the crowded place and makes no other arm more than 3% slower. This changes the decision of
  2026-12-25 in that one point. Not taken: both built together (one review of two mechanisms, later); part one only (the
  joined list's time stays as it is).

## 12. State

- 2026-12-30: measured, tried on a throwaway copy, this plan written.
- 2026-12-30: reviewed by an independent agent (Opus): revise, 10 findings, all checked and folded in. It compared the
  shared fill with the plain one on 30,000 random graphs (3.56 million columns, 1.54 million shared, 11,266 cases with
  barred copies): 0 differences, and a planted wrong column is found. The large findings: the cost of the look had no
  gate; the AVX2 copy was missing; the kept places must belong to one state; the edge search's marks need base and row;
  the reason the edge flag is safe was not stated; the row on shared columns named the wrong tests.
- 2026-12-30: part one built (`graph/columns.rs`, `graph.rs`, `graph/cert.rs`), its two tests first. Reviewed by an
  independent agent (Opus): no input gives another output in 198,249 bands, 80,485 states and 49,140 reads at the judge's
  own sites. It planted 25 faults; six passed the new tests. The random graphs now hold the shapes that show them, and one
  weak spot no production code reaches is closed (a path run again left the kept band of the run before).
- 2026-12-30: part one passed gates 1 to 5 (section 9). Gate 6 waits for the operator's login.
- 2026-12-31: gate 6 passed (section 9). The trial of part two fails bar two on x86, so by section 11 part two is not built
  (section 6).
