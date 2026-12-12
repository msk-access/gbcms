# #335 phase 2: shared scans, the judge's work and a narrower fetch (S2, S3, S5)

Status: approved 2026-11-16 (operator: "Approve as drafted": the options, the order and the budget; D2 decided (a), accept S5's log change; D3 open) · plan-first (`plan-first.md`); Stage 3 of the 6.8.0 order (`420-cycle-order.md`) ·
base develop 473e8920 (S1 #439 and S4 #440, #441 merged) · phase 1: `335-exact-speedups.md`
Reviews: 3 (S2's, S3a's, S5's) · New count conditions: 0 (speed changes add none) · Builds: 7 (`fin473`, `s2`, `s3a`, M4's counter builds `m4` and `m4b`, `s5`, the baseline `dev03b`) ·
HPC batches: 1 (M4, with phase 1's reserved rerun of M2's two IMPACT cells) · testing is counted, not capped (operator, 2026-11-17; §5)

## 1. The class

- **The work:** the time a run spends finding, decoding and scoring the same reads again, or reading
  records that no row needs. Three sources, each measured (phase 1, HPC M2 and M3, develop 1b11ffea):
  - **The scans (the rules path):** each row, and each part working for it, walks the whole read cache of
    its bin to find its few reads (the row loop 1 to 23% of CPU, the guard 1 to 18%).
  - **The fetch (both paths):** BAM fetch and decode is 26 to 82% of the rules path's CPU (78 to 82% on
    IMPACT) and 4 to 39% of the judge path's (most at 1,000 rows). S1 (`libdeflate`) cut part of it.
  - **The judge's programme:** one banded programme per state, per read, per row, with exact ties. At
    ACCESS 20,000 rows x 1 BAM it is 67% of all CPU: the fill 30%, the walks back through the cells 21%,
    the set-up per state 15% (M2 `perf`). Reads whose best score is 0 hold 87% of the scoring clock (M3).
- **The principle:** remove repeated or wasted work at its source. Never change what a read is called, an
  output field or a `--verbose` log line, unless the operator decides a log change (as for S4).
- **Invariants:** 1, binning invariance (S2 and S5 change which records a rule walks; each rule keeps its
  own test); 2, one quality contract (the judge's fast path gives the same scores, ties, bands and paths);
  3, output-aware (compute only what is read). 6 and 7 are not touched: no call changes.
- **Instance:** none (a class of cost, not a row).

## 2. What already touches it

- Phase 1 (`335-exact-speedups.md`): S1 and S4 merged, S1b dropped, M1 to M3 measured, the gate (18 arms,
  every output field, four whole-log arms).
- Research of 2026-11-16 (local, `scratchpad/speed2/plan2/`), on develop 473e8920:
  - the scans and the fetch (Opus; `s2_s5.md`; the cache and fetch code read in full);
  - the judge (Opus; `s3_judge.md`; `judge/` read in full; M2 `perf` and the M2 account);
  - the outside survey (Fable; `external2.md`; htslib, samtools, the C++ GBCMS, GATK, Octopus, vg, BWA,
    Edlib, Parasail, cgranges, COITrees, rust-lapper, rust-bio, rust-htslib, noodles; sources opened);
  - the local profiles (Sonnet): blocked, no result (section 4, M0).
- Outside, in short:
  - Octopus and BWA skip the programme when a read equals the haplotype; only the zero-mismatch case is
    exact (vg's 4-mismatch shortcut is not).
  - GATK's haplotype-prefix reuse is switched off in its main loop, and GATK tests it to 1e-9, not bit
    for bit. Parasail tests scores and whole trace tables against its scalar code; bwa-mem2 checks that
    its whole output is identical.
  - Only sorted starts with a running maximum end, and the cgranges-style tree (rust-bio's
    `ArrayBackedIntervalTree`), give a row's reads in cache order. COITrees, superintervals and
    rust-lapper do not: the first-mate rule would then pick another read.
  - htslib's multi-region iterator returns each record once, in file order, but it is not in
    rust-htslib's safe API, and for gaps under about 16 kb it reads the same compressed blocks as one
    wide fetch.
- Earlier claims, checked against today's code: `decided_states` gives each state `decided`'s score and
  band (proved); `placed_alone` holds everything the programmes read (proved); J2's cut 4 is **not**
  exact (the skipped nested build writes DEBUG lines); the 2026-11-14 survey's R4 (fetch the one-row
  regions) is **not** exact (finding F1, section 3.8).
- Tickets: #335 (J4, the judge's speed), #150 (deep-bin fetch), #312 (per-variant read slicing), #412 (SNV
  rows routed to the judge), #406 (memory). Rules: decision protocol §6, `speed-floor`, REJ-20261114-002.

## 3. Options (each its own build and PR, so each gain is its own)

| Option | Source it removes | Path | Gain (E, unless M) | Effort | Exact |
|:--|:--|:--|:--|:--|:--|
| **S2** shared scans, with **V** | the whole-cache walks; a CIGAR copy at each look; bases decoded before the position test | both | rules 25-40% dense, 2-6% sparse; judge 5-15% (V 5-9%); prototype -40 to -50% (M, older code) | medium | proved |
| **S3a** the judge's small items (P, N, F, M) | paths never read; the read-need test's repeats; the found-allele check's repeats | judge | 8-10% of the judge | low-medium | proved |
| **S3b** the certificate and the call on demand (C, D) | full programmes for the best-score-0 class | judge | 27-44% of the judge (central 37%) | high | if Theorem T holds in code (oracle) |
| **S3c** shared band, copy check and first columns (B) | per-state set-up repeated across a site's states | judge | 6-7% | medium | if the bands are equal (oracle) |
| **S5** a narrower fetch | records no row reads; bins that overlap | both | rules 35-60% at 1,000 rows, 10-25% at 5,000, 0-13% at 20,000 | medium | rows: proved; **log: changes** |
| **K** a SIMD fill (later) | the scalar fill that stays after C | judge | about 2% after C (9-15% without) | high | 32-bit lanes; 16-bit if n + C < 1,170 |

### 3.1 S2: shared scans (with V)
- **The source and the class:** 13 walks over the whole bin cache per row (the row loop, the
  `OBSERVED_ALLELE` scan, the tolerance scan, the judge's site filter, four guard passes, two junction
  walks, three RNA walks); 45 places that copy a CIGAR (`cigar()` copies; `cigar_cached()` borrows); 4
  places that decode a read's bases before its position test; `clip_to_fragment` decodes the CIGAR up
  to four times per record. The judge decodes a read's view and CIGAR again in each of its parts (V).
- **The change:** per bin, after the cache is built, two arrays: the largest read end so far and the
  smallest read start still to come. A rule with the interval [lo, hi) reads only the run from the first
  record whose running end passes lo to the last record whose remaining start is below hi, and keeps
  its own test inside the run. Each cached record decodes its CIGAR once; every helper borrows it. The
  guard tests the position first. V: one read view and one CIGAR per record per row for the judge.
- **The proof:** a record before the run ends at or before lo; a record after it starts at or after hi.
  So its span cannot meet [lo, hi), and each rule's own test needs the span to meet its interval (one
  lemma per rule, listed in `s2_s5.md` §2.4). The run is one slice of the cache, so the order is kept.
  The proof holds for any cache order. The CIGAR sums are the same integers in the same order.
- **Worked example (made-up numbers, to show the mechanism; M5 measures the real ones):** a bin of 4,000
  cached reads with 20 rows. Today each row looks at all 4,000 reads (80,000 looks), and each look decodes
  a CIGAR list. With S2 a row reads only the run that can meet its window, about 300 reads (about 6,000
  looks), and no look builds a list.
- **The oracle:** for each rule, the run's accepted records equal the whole-cache filter, index for index,
  on random clusters with clipped reads; `ref_end` from the raw CIGAR equals `cigar().end_pos()` on random
  CIGARs (op codes 0 to 8).
- **The log:** no `--verbose` change. In RNA, `--trace` shows fewer filter lines (`--trace` is not in the
  gate's log arms).

### 3.2 S3a: the judge's small proved items (P, N, F, M)
- **P:** a path is traced only where a reader reads it; one walk gives both the path and the steps (2-3%).
- **N:** the read-need test's exact cuts 1, 2, 3, 5 and 6: one `kept` call per read per `settle`; stop when
  the need is met or cannot be met (the test is monotone in the count); score the states together
  (`decided_states`, proved equal); score alike reads once, weighed by their number (4.5-6% before S3b).
- **F:** the found-allele check scores the given graphs once per read, not once per found allele (0.4% at
  ACCESS 20,000 x 1; more where found alleles are many, as on HG002).
- **M:** small items: the per-read clock and level check only when tracing; keys without per-read lists
  (about 1%).
- **Out:** J2's cut 4 (DEBUG lines go missing); returning `kept` as the final site (DEBUG lines go
  missing); reusing the site build's scores in the read call (another graph set, another band).

### 3.3 S3b: the certificate and the call on demand (C, D)
- **The source:** for every scored read, every state runs the full banded programme, the edge search and
  two tracebacks. Most state scores are read only through comparisons: a margin of 4, a floor, the first
  best (`decide.rs:336-384`, `476-481`, `1099-1103`).
- **The change:** C, a truncated programme (the certificate): per column, a bit set of the cells whose
  value is at or above a level L. At L = -6 no gap fits, so two bit sets per column are enough. It gives
  the exact score, end, edge flag and path of every state that scores 0 or -4: every state of a
  best-score-0 read at an SNV row. D: the call asks for a state's exact value only where a proved bound
  does not settle its decision; such a state runs the full programme, as today.
- **The proof:** Theorem T (`s3_judge.md` §5.2): the truncated recurrence gives every cell at or above L
  its exact value, so every state that scores at or above L gets the full programme's score, end, edge
  flag and path. Open obligations, as tests: O1, the certificate equals `run_reference` and `run_from` on
  random graphs and reads (exact, one mismatch, indels, soft ends, masked bases), every returned field;
  O2 and O3, the list of every reader of a state's score is complete, and each is a comparison that the
  bound settles.
- **Worked examples** (`s3_judge.md` §5.3, §5.5):
  - A read of 150 bases at an SNV row that spells ALT exactly. The row has four states: REF, ALT and the
    two other bases. Today: four full programmes, four edge searches, eight tracebacks. With C: four
    certificates (two bit sets per column). ALT scores 0; REF and the two other bases score -4 (one
    mismatch at the row's base). All four are exact, so no full programme runs.
  - A read at a one-base deletion row that spells the deletion. The deletion state scores 0 (certified).
    REF needs a gap, so it scores -7 or less: the certificate gives only that bound. `lost` needs the
    losing state's exact score and path, so REF still runs the full programme (or the deeper certificate
    at L = -8, §5.4).
  - A read whose best score is below 0 (a sequencing error): each state runs exactly where a bound does
    not settle its decision, so the worst case is today's work.
- **Measure first:** M4 (section 4) says how many state runs C covers and what it costs.

### 3.4 S3c: one band, one copy check and shared first columns (B)
- A site's states share the band, the check for copies off the band (Lemma K), and REF's first columns.
  Exact if the bands are equal array for array (oracle: shared against per-state, every field). 6-7%.
- **Measured on develop (2026-12-11; Mac, 4 threads, `--read-judge sequence`; Time Profiler, inclusive
  shares of the process's samples; counter build `s3cm`, whose MAF rows equal develop's on all nine arms).**
  The set-up is the band build, the copy check and its reach test (the reach test is called only from the
  copy check). The fill is the programme.

  | Arm | Band build | Copy check (reach test in it) | Set-up | Fill |
  |---|---|---|---|---|
  | HG002 primary, insertions, deletions | 3.7-4.8% | 1.0-2.5% (0.3-1.1%) | 4.7-7.3% | 45-66% |
  | HG002 complex, tandem repeats | 3.1-3.9% | 2.2-3.8% (0.9-1.4%) | 5.3-7.7% | 59-60% |
  | Local panel | 2.6% | 3.6% (1.5%) | 6.2% | 53% |
  | IMPACT 5k, IMPACT 20k, ACCESS 20k (production-like) | 3.7-6.5% | 5.6-9.3% (2.7-4.6%) | 9.3-15.8% | 30-39% |

  Counts: on the HG002 primary arms a call has 2 states (REF and an indel), and almost no band equals an
  earlier one (0-0.8%), so S3c gains little there. On the production-like arms 82-86% of calls have 4
  states (REF, X and two other bases); REF's band equals a later state's in 84-89% of calls; 40-42% of
  the bands built equal an earlier band of the read; 64-65% of copy checks follow a check on an equal band.
  The share is not under the estimate on the production-like arms, so S3c is built.
- **Design.** Three parts. Today's link (`Graph::layout_until`) stays as it is and is tried first.
  1. *The frame link (once per site's graphs, `link_all`).* Two state graphs are in one frame when both are
     topological and they have the same length, coordinates, edges (each base's predecessors and
     successors, in order), copy of a zone per base, and copies (`copy_sets`). Segments may be cut
     differently, so REF's graph (not cut at X's span) and a substitution's states can be in one frame.
     Each state links to the first earlier state of its frame (its root) with two intervals: the bases
     whose base differs from the root's, and the bases whose reach rule differs. A base's reach rule is
     a pair (lo, hi): (coordinate, coordinate + 1) for a reference base, the segment's span for a row's
     base. `in_reach(v, trim)` is `lo < trim.1 && hi > trim.0` for both kinds.
  2. *The band and REF's first columns (per read and step, `decided_states`).* A state takes its root's
     band where (a) the read's planned reach and half-widths (`bands`) are equal for the two graphs, (b)
     `range(trim)` is equal, and (c) `in_reach` is equal at every base of the reach-rule interval. It
     takes the root's columns before the first base where their bases differ, as a state laid out alike
     does today. The root of a substitution's frame is REF, so X takes REF's band and first columns, and
     the other bases take X's (today's link), or REF's where X does not run at that step.
  3. *The copy check (Lemma K).* A state whose band is the band (the same object) on which an earlier
     state of its frame ran a full check at this step takes that check's per-base states before the
     first base where their bases differ, and computes on from there. Where that check found no copy,
     it stops past the last base where their bases differ and past every successor of a base whose
     state differs. The full check keeps its reach test and states in its workspace (no allocation).
- **Proof: the band.** `GraphBand::new_barring` gives each base v of `[v0, v1) = range(trim)` the rows
  `(1, 0)` where v is out of reach, barred or the read is empty, else `1 + #{rp < c - h}` and
  `#{rp <= c + h}` with c = `coord[v]` (inside a segment the moving search gives these partition points,
  because coordinates do not fall inside a segment and the read's positions never decrease: `graph_read`
  keeps a running maximum; the test against `new_reference` holds this). `off`
  and `cells` follow from the rows. So the band is fixed by `range(trim)`, and per base by `in_reach`, the
  barred flag and the coordinate, with the read's positions, `half` and `trim`. For a state and its root:
  `trim` and `half` are equal by (a); `range(trim)` by (b); coordinates and each base's copy by the frame;
  `barring(taken, free)` reads only `copy_sets` (`Graph::allows`), equal by the frame; `in_reach` is equal
  for every trim at a base with the same rule, and by (c) on the interval. So `v0`, `v1`, `lo`, `hi`,
  `off`, `cells`, `trim` and `barred` are equal. Every reader of a band reads its fields, the state's own
  graph and `band.reached(g, v)` (in range, in reach, not barred), which is equal by the same argument.
- **Proof: the first columns.** `run_from` fills base v's column from the band's rows at v and at v's
  predecessors, the predecessors' cells, v's base and the read. With equal bands and equal edges (the
  frame), the cells of every base before p (the first base where the bases differ) are equal, by
  induction in the graph's order (each predecessor lies before its base). The best total and ends before
  p are the maximum over those cells, so they are equal too. This is today's argument for states laid out
  alike, with "the same frame and an equal band" in place of "laid out alike".
- **Proof: chains.** Today a giver never takes columns itself. Now X can take REF's columns and give its
  own to the states laid out as X. A giver that started its run at q keeps its snapshot at base s only if
  s >= q. A state takes a giver's columns only where that holds; else it runs from its first base. Either
  way each cell is its own run's. So that the guard does not refuse (a state laid out as X that differs
  from X before X's first difference from REF, for example an MNV whose first base is REF's), X takes
  REF's columns only before the least of its own first difference and the first differences of the
  states laid out as X that run at this step. Before that base X's bases equal REF's, so the first-columns
  proof holds for it; the takers' bases are at or past it, so every taker passes the guard. Found by the
  adversarial review (2026-12-11); the oracle test asserts no state is refused its columns.
- **Proof: the copy check (Lemma K).** The check's state at a base v in reach is
  `st(v) = ((OR of st(u) over v's predecessors u in the band and in reach) << 1 | firsts) & mask(base(v)) & lanes`,
  and 0 out of reach; v is a copy off the band where a lane's last bit is set in `st(v)` and the band does
  not hold that lane's row at v; the answer is true at the first such v. Take two graphs of one frame on
  one band (so the same bases in reach and the same predecessors), their bases equal outside a set D.
  (1) `st_i(v) = st_j(v)` for every v before min D (induction), so a copy that j found before min D is
  i's too. (2) Else i computes from min D. (3) Where j found no copy, let F be the greatest successor of
  any base computed so far whose state differs from j's. At the first v past max D and past F, every
  predecessor of v (and of every later base) has j's state, and v is not in D, so every later state is j's
  (induction), and j found no copy there: i finds none. The scan stops there. A lane holds 20 bits and a
  difference moves up one bit each step, so it leaves every lane within `COPY_K - 1` = 19 steps of D; the
  scan covers about those bases. D is inside the hull of the two states' differing-base intervals
  against their root (a base where both equal the root's bases is equal in both).
- **Where it does not hold (today's work runs):** REF against an indel (the lengths differ: the HG002
  primary arms); a context row that conflicts with X (REF's graph holds it, X's not, so the edges differ);
  a read whose reach cuts an MNV's span (check (c) fails); different planned reaches (the length changes
  near the read differ); a root that does not run at this step (decided at an earlier step); a root the
  certificate settled or failed (its band is still taken, its columns are not, as today); a giver whose
  snapshot lies before its own start (kept as a guard; the start rule in "chains" leaves none); a copy
  check whose band was built at another step or not checked
  in full by an earlier state of the frame.
- **Spliced frames (shape b, D10).** Under (b) a spliced read is scored on a frame over one spliced
  reference per junction set: a linear reference whose bases are the exons' bases in order, its
  coordinates the frame's own (contiguous) or the genome's (they jump by the intron at the junction). The
  proofs read only the per-base arrays (coordinates, edges, copies, reach rules) and compare them
  directly; they assume only what `new_barring` assumes today (coordinates do not fall inside a segment,
  and the read's positions never decrease: a builder of a spliced read's positions must keep this). So
  they hold for spliced frames of both kinds. The judge does not yet score spliced reads
  (`decide.rs` `read_view`, depth only); the tests add made-up spliced frames of both kinds.
- **Oracle tests:** (1) whenever a state takes its root's band, the band it would build itself is equal
  on every field, and `reached` is equal at every base; (2) `decided_states` with the frame links gives
  each state's own `decided` score, band, path and steps, and the same as with the frame links off; (3)
  the copy check from an earlier state's states equals the full check, with the earlier check's copy
  before, at and after the first differing base, and with no differing base in the band, on bands built
  as the judge builds them (a zone's copy barred, the reach cut close to the read). Each on site-like
  frames (REF uncut, substitution states of 1-4 bases cut at their span, now and then states at places of
  their own, context bubbles and deletions, now and then an insertion longer than the slack, copies of a
  zone) and on spliced frames of both kinds; (2) also with the certificate on every narrow band in a
  quarter of the cases, and reads that run the full programme alone; (4) an SNV site the judge builds:
  X's frame root is REF, and X takes REF's band.
- **Set aside (each its own proof or decision):** the reach test kept in the band (the work-space test's
  count of a band's bytes would need a new term: an existing test's expectation, so the operator first);
  cutting `v0..v1` to the bases in reach (32-48% of the bases on the production-like arms; it changes the
  band's arrays against develop); and cutting REF's reference at X's span (`s3_judge.md` §8 B: it can
  reorder bases where a row starts at the cut, and so change which tie is kept).

### 3.5 S5: a narrower fetch per bin
- **The source:** a bin fetches its whole span, so a sparse bin decodes many records no row reads (8.5
  times what rows read at 1,000 rows, older Mac measure). Neighbouring bins overlap by about 450 bases,
  and by up to a window after a cap split (a record decoded up to 5 times in dense hotspots).
- **The change:** per bin, the merged union of the members' rule intervals (S2's functions, cut to
  today's bin), fetched one region at a time with rust-htslib's `fetch`. A record the region before
  already returned is dropped. If records arrive out of order, the bin falls back to the wide fetch.
- **The proof:** with S2's lemma each rule reads only records that meet its own interval. Those records are
  all in the union and arrive in file order, so each rule reads the same records in the same order. The
  regions are the rules' own intervals, not the one-row read windows (F1 shows those are not enough).
- **The log changes (D2, decided 2026-11-16: (a); the operator: "accept the S5 log change (a)"):**
  1. the DEBUG line per bin, "Bin tid=... : N reads cached (M filtered ...)": the counts of the regions;
  2. the WARN lines per BAM that count records with no bases or no qualities: records outside every row's
     reach are no longer counted. These counts depend on the bin geometry today and still do with S5:
     two rows' pieces merge into one region only inside one bin, so a record between two rows is read
     when they share a bin and not when they do not (S5's review, 2026-11-17; this page said "with S5
     they do not", which was wrong);
  3. `--trace`: fewer filter and clip lines;
  4. a corrupt record outside every row's reach no longer stops the run (develop stops with an error).
- **Worked example:** two rows 6,000 bases apart share one bin (`BIN_WINDOW` is 10,000, `engine.rs:108`),
  so today the bin decodes every record of those 6,000 bases and 5,000 more past the last row. With S5 it
  decodes only the records that overlap each row's rule intervals: the read window of an SNV row (its base
  and 5 more each side), up to 300 bases each side for a row the exact-carrier rule judges.
- **Not used:** htslib's multi-region iterator (the repo's first `unsafe` code; CRAM not proved).

### 3.6 K: a SIMD fill (decided after S3b is measured)
- One read per lane, the same graph for all lanes, scalar traceback. 32-bit lanes are exact by
  construction (integer add and max do not round); 16-bit lanes are exact while n + C < 1,170, checked
  per read. After C only about 13% of the scoring is left, so K may not be worth its risk.

### 3.7 The floor arithmetic (judge path, CPU per read-row pair; `s3_judge.md` §10)

| Cell | Floor (the C++ tool) | Today (M2, before S1) | After S2, S3a-c (central) | Against the floor |
|:--|--:|--:|--:|:--|
| ACCESS 20,000 x 1 | 12.2 us | 65.0 us | 24.6 us (19.8 to 35) | about 2.0 times over |
| ACCESS 5,000 x 9 | 21.4 us | 68.8 us | 26.5 us | about 1.24 times over |
| ACCESS 5,000 x 1 | 32.5 us | 70.2 us | 27.6 us | meets (0.85) |

- Exact options give about 2.6 times on CPU at ACCESS 20,000 x 1 (range 1.9 to 3.3); that cell needs 5.3.
  Five of the eight production cells would meet the floor; ACCESS 5,000 x 9 and IMPACT 20,000 x 1 would
  be about 1.2 times over; ACCESS 20,000 x 1 about 2 times over.
- To close the rest, every one of these is needed, each exact but none yet measured: the certificate at a
  tenth of the scalar cost on 95% or more of state runs; no exact work for the other-base states unless a
  decision needs it; the read call's glue at about 2 us; the site build at about 1.5 us per pair; S2 and S5
  on the shared part. Even then the cell is near the line. D4 (after M4) is yours.

### 3.8 Two findings outside #335 (each for its own ticket, by the decision protocol)
- **F1, a gap in invariant 1:** the long-deletion junction judge's scan for other alleles
  (`junction.rs:1140-1141`) reads reads that start up to `mh + 3 - pad` bases past the row's read window.
  Production bins reach 5,000 bases past every row (`engine.rs:203-205`) and no CLI option sets the
  window, so CLI runs are not affected. The one-row geometry (window 1, cap 1) misses those reads. Found
  from the code; not yet reproduced with reads.
- **F2, a cache that can differ between runs:** the verdict cache's key (`decide.rs:1309-1314`) leaves out
  qualities, MAPQ, tags and mate fields. A record duplicated byte for byte except those gets the first
  copy's call only while the thread's budget has room (`judge/mod.rs:292-301`), and the room depends on
  which bins ran on that thread before. Rare (a normal BAM has no such duplicate). Found from the code;
  not reproduced.

**Out (not exact; on record):** caps or samples of reads; the 4-mismatch gapless shortcut; adaptive bands,
X-drop, Z-drop; a band cap without proof; 8- or 16-bit cells without a bound; tolerance testing; a pruned
score that a reader reads later; interval indexes that lose the cache order; J2's cut 4; reusing
site-build scores; WFA or bit-parallel distance as the scorer; any floating-point reordering.

### 3.9 RNA in the speed work (operator, 2026-11-17)

**The direction:** "Judge is eventually shared by both so if the optimization plan dont include RNA its
twice the effort." The judge counts DNA in 6.8.0 and RNA from #333 (spliced reads judged on their spliced
reference; the per-transcript counts and ASJD following the verdict). A speed design for the shared
scorer is built once, for both (decision protocol §7).

| Item | Touches the shared scorer | For RNA |
|:--|:--|:--|
| S2 (merged), S5, source fix A | no | already gated on RNA: the RNA tier's 33 runs, the RNA fill-out, the FORTE arms; A's census holds the 10 FORTE BAMs |
| D9, the spliced cache (`335-source-fixes.md` §4.2) | no (the rules path) | RNA only: fixed and measured on the RNA arms in this cycle |
| S3a (merged) | yes | its cuts are checked again once the judge reads RNA, in #333's gate |
| Source fix B (F2-a) | yes | DNA now; RNA calls each record up to 3 times per row (main, per-transcript, ASJD): the pure per-record reuse is designed with #333, once |
| S3b, S3c, K | yes | designed after #333 fixes how a spliced read enters the judge's graph, and measured on DNA and RNA arms together |

**New measurement M12 (before S3b's design):** #333's design spike (Opus): how a spliced read enters the
graph (a spliced linear reference per set of junctions, as the rules path builds, or splice edges in the
site's graph, which the graph was laid out to take); and the size of RNA's judge work on FORTE: reads per
row, the share spliced across a row, junction sets per row (counts only; the local FORTE arms and the 10
FORTE BAMs on HPC).

**Forks for the operator:**
- **R1, scope.** (a, recommended) Build #333 in this cycle with RNA under the judge as an opt-in, so the
  scorer's speed work is built once and measured on both; RNA's default is decided at the freeze by the
  same bars as DNA (every arm, PHI included, the speed floor, the HPC gate). This amends D3-B of
  2026-11-12: #333 moves back to 6.8.0, and RNA's default stays the rules path unless it passes. (b) Make
  the judge RNA's default in 6.8.0 now: D3-B reversed in full, and the release waits for #333.
- **R2, order.** The scorer is already a graph DP in which a splice is one more edge (`graph.rs:8-11`:
  "a splice (RNA) or a breakend junction (an SV) is one more edge"), S3b's certificate is written over a
  cell's predecessors in that graph (`s3b/DESIGN.md` §2, `PRE0`, `PRE4`), and K's fill takes "the same
  graph for all lanes" (§3.6); each node's band of read rows is placed by genome coordinate
  (`graph.rs:462-484`), which a spliced read's bases follow across its `N`. So the speed designs do not
  assume a straight haplotype. (c, recommended, 2026-11-17) Go on with S3b, S3c and K now, with their
  proofs and tests built on graphs with splice edges (made-up spliced sites) from the start; S3b already
  waits for fix B and D7. M12 then checks the one geometric assumption (the band's placement across a
  long jump, `graph.rs:462-484`) and sizes RNA's work on FORTE. (a) Pause S3b, S3c and K until M12
  reports. (b) Go on with S3b on DNA alone and adapt it in #333 (the double effort).
- Either way, moving #333's milestone and the text of #331 and #333 are public-repo changes: drafted for
  the operator first ("send it").

**Decided (operator, 2026-11-17: "R1 (a), R2 (c)").** #333 is built in this cycle, RNA under the judge
opt-in, its default decided at the freeze by DNA's bars; S3b, S3c and K go on, their proofs and tests
on graphs with splice edges from the start; M12 checks the band across a long jump and sizes RNA's
work on FORTE.

### 3.10 M12's result: how a spliced read enters the judge (2026-11-17)

M12 (Opus; `scratchpad/speed2/m12/`, probe `probe_graph_splice.rs`, results `probe3.log`; made-up exons of
220 bases, introns of 60 to 5,000, 80-base reads of five kinds, brute force on every haplotype as the
oracle):
- **Splice edges in the site's graph (shape a) break the band's shortcut.** The full programme over every
  base is exact (1,656 of 1,656 reads), but the stand test (`stand_floor`, `score.rs:535-548`) assumes
  that leaving the band costs an indel, and a splice edge moves the coordinate by the whole intron at no
  cost: at intron 60, 7 of 36 reads (and 55 of 144 state scores in the read call) stand with a wrong
  score (e.g. brute force -8, the band -21). At introns of 100 or more, the band's rows on the two sides of
  the junction share none (about 20 rows apart), so every spliced read goes to the full programme over a
  reach that holds the intron: 6x to 114x the cells (20.7k-420.7k against 3.2k-3.7k). The reach is a
  coordinate interval (`graph.rs:1341-1346`), so a read whose positions do not follow the junction cannot
  reach the other exon. DNA is not affected (a deletion's jump widens the band, `graph.rs:1350-1359`).
  The comment at `graph.rs:8-11` ("a splice is one more edge") is true of the graph, not of the band.
- **One spliced reference per junction set (shape b), as the rules path builds (`carrier.rs:1531-1612`),
  is exact at DNA's cost:** 1,656 of 1,656 reads equal brute force; the narrow band decides all but 2, at
  3.1k-3.8k cells. Under it S3b, S3c and K hold as for DNA; their test sets add spliced frames (the frame's
  tandem tracts and masks computed on the spliced reference; K's lanes share one frame).
- **Its limit:** a short overhang the aligner did not splice (3-8 bases into the intron, or clipped) is
  judged on the genome, as the rules path does today; judging it on the junction's frame too is a count
  rule for #333's decisions.
- **FORTE, local** (the tier's 33 FORTE runs, 94 rows, 46,787 reads at the rows; counts only, through the
  sanitizer): 41.3% of the reads are spliced near their row; junction sets per row median 1-2, at most 10
  (187 over 94 rows, so about 2 spliced frames per row); unspliced short overhangs 3.3%.

**Decision D10 (#333's site shape):** (b), recommended; (a) only with a new stand test and an
edge-following reach, at up to 114x the cells per spliced read.

## 4. Measurement, fixed before the runs

- **M0, the reference files (blocked 2026-11-16):** from this session, reads of `~/Downloads/genome.fa`
  and of the OneDrive copy of `Homo_sapiens_assembly19.fasta` hang. The gate reads them too. Fix: copy
  both, with their `.fai`, to `~/test/gbcms/refs/`, check the sizes, and point the manifests there.
- **M5, no build:** local profiles on develop 473e8920 (HG002 `sv` and `pri`, the panel; both paths;
  shares only); the counts from the `--verbose` bin lines: records fetched per bin against records in the
  union of its rows' reaches (S5), looks against reads used (S2).
- **M4, a counter build (never merged):** per programme run: the state's class, the band step, the band's
  rows, the score (the share at 0 and -4, at -7 and -8, and below); per row the site type and states;
  `build_core`'s parts. Locally on HG002 and the panel; on HPC at ACCESS 20,000 x 1 and 5,000 x 9, with
  the reserved rerun for M2's two IMPACT cells on Gold 6348 nodes (your yes first).
- **The gate for every option (bar: 0 differences):** phase 1's 18 arms against a new baseline (develop
  473e8920), every output field of every row, the four whole-log arms; plus the option's oracle tests,
  `cargo test` and `pytest`. S5's log arms are compared under D2's rule: every line identical, except
  (1) the per-bin DEBUG line "Bin tid=T S-E: N reads cached (M filtered: ...)", which keeps its bin (tid,
  start, end) and may change its counts, and (2) the two per-BAM WARN lines "skipped N record(s) stored
  without bases (SEQ '*')" and "... without base qualities (QUAL '*')", which may change N or be absent.
  The gate gets this mask with the S5 build. `--trace` is not in the log arms. The fourth change (a
  corrupt record outside every row's reach no longer stops the run) gets its own test with a made-up
  BAM. The CHANGELOG names all four.
- **The gain (HPC, your yes first):** pf77 times S2, S3a and S5 against develop; pf78 times S3b and S3c.
  The rules of pf75: the 8 production cells, both paths, 3 repeats, order rotated; CPU is the main number.
  An option is kept if the gate holds and it cuts CPU on a path; a cell worse by more than 3% of CPU
  comes back to you. Peak memory is reported beside each cell. It may rise when time falls and every
  output is identical, up to 2 times develop's peak before phase 2 (`fin473`) on every timed cell, for
  the phase as a whole; a cell above 1.5 times is named in the report, and one above 2 times comes back
  to you (operator, 2026-11-16: "I am ok with memory increase as long as we can reduce time and
  maintain accuracy", "Not unlimited increase", "I am ok with 1.5 to 2x increase"; this replaces the
  earlier 10% limit). S2 and S5 reach RNA too, so pf77 holds the FORTE RNA cells (rules path).
- **What this cannot see:** whether ACCESS 20,000 x 1 reaches the floor before S3b is built (M4 says how
  much S3b can cover); timings on this Mac are not speed results.

## 5. Budget and stop rule

- **Testing is not capped** (operator, 2026-11-17: "why do we have limits, we should sumbit to HPC as
  required ... testing is core part so we should not limit it"; `plan-first.md` §5). Builds, reviews and
  HPC test batches run as the work needs them, and the cost log counts them. Until then the plan held 9
  builds, 5 reviews and 3 batches plus one rerun.
- **Every option still gets:** its own build, the gate, and one adversarial review (Fable) of its diff
  against its proof; each kept option is timed on HPC (pf77, pf78).
- **The stop rule, by content:** an option with any output difference the plan did not accept is
  dropped, not mended by accepting the difference. A change of design or of a decision comes back to
  you. K, and any option not listed here, needs its own page.

## 6. Work and models

- Opus: each option's code design and its proof (S3b first). Sonnet: the builds, the gate arms, the
  timings, the profiles. Fable: the adversarial review of each diff. Haiku: mechanical scans (every
  `cigar()` site, every whole-cache walk).
- Every brief carries the PHI rules in full, also for a code-only agent (2026-11-16: a code-only agent
  listed the HPC copy-back folders to find M2's files; no identifier was printed).
- **Order:** M0 and M5 (no build) → S2 with V → S3a → M4 → S3b → S3c → S5 (after D2) → pf77 and pf78 →
  the K decision and D4. Each kept option lands as its own PR to develop with its gate evidence.

## 7. State

- 2026-11-16: research done (four agents; the profiles blocked by M0); the page drafted. M0 cleared at
  10:14 (ERR-20261116-001); M5 restarted at 10:15. The S3b worked example corrected (four states at an SNV
  row, all certified; the deletion-row case added). Approved at 11:14 as drafted; D2 (S5's log) and D3
  (F1, F2 tickets) open. S2 with V started (branch `feature/335-s2-shared-scans`, from 473e8920).
  M5 done (11:20; local shares, Mac, 4 threads): on the judge path the site build is 45-58% of CPU on
  HG002 and a 35-row panel (about 14% at ACCESS on HPC), and the read-need test 5% (HG002 primary), 31%
  (HG002 SV) and 57% (the panel), so N's gain depends on the data type; the site build outside the
  read-need test (40% at HG002 primary) has no option yet, and M4's `build_core` profile is the first
  step. Rules path: S2's scans 14-19%, fetch and decode 3-21%. The counts half of M5 (records fetched
  against records used) waits for S5. M6 (pf75's table, no new run): one sample, as Nextflow runs it
  (one BAM, 4 CPUs), keeps its CPUs 86-98% busy on the judge path and 53-94% on the rules path, so a CPU
  cut is a wall-time cut on the judge path.
  11:50: D2 decided, (a): S5 may change the four log outputs of §3.5; the gate's rule for them is in §4.
- 2026-11-16, S2 with V (branch `feature/335-s2-shared-scans`; Opus wrote it, Fable reviewed it):
  - The code: a bin's `ReadCache` keeps each record's decoded CIGAR and the two bounds; 13 walks read
    only their run; 45 CIGAR copies borrow the kept list; the judge's call takes the view its site was
    built from. A record whose CIGAR holds an op code 9-15 is not decoded at the cache build and lies in
    every run, so a corrupt file stops at the same record, line and message as develop (found in our own
    check: the first version stopped earlier, before develop's DEBUG lines, and at another panic site).
  - The review (round 1, Fable): no input that breaks exactness; test gaps (narrowed intervals that
    passed, five walks without an old-against-new test, a stale copy of each rule's test) and one memory
    point (views kept for rows with no site), all fixed. Of 35 mutations, 29 fail a test and 6 cannot
    change what a rule reads. The production changes after the review (two extracted functions, shared
    predicates, the two view drops) were read line by line: each keeps develop's order of tests.
  - The baseline `fin473` (develop 473e8920, build 1): 0 rows differ from `fin682` on all 18 arms; the
    only log difference is S4's approved one on `logs_rnafill` (350 and 70 lines, as on 2026-11-15).
  - The gate on `s2` (build 2: 473e8920 plus the patch, sha256 7b29efad8b5bfac1, test lines added after
    it only): **0 differences on every arm**, every row and the four whole logs (`logs_rnafill` 6,900
    lines). Local tests: clippy and cargo test (563 passed), pytest (2,769 passed), ruff, black, mypy, all
    rc=0. The gain is pf77's (HPC; your yes first).
- 2026-11-16, S3a (branch `feature/335-s3a-judge-cuts`, from develop dcba8a94; Opus wrote it, Fable
  reviewed it):
  - The code: P (one walk back gives a state's path and its steps); N's cuts 1, 2, 3, 5 and 6 in the
    read-need test (each group's call on `kept` once per `settle`; the count stops once its answer is
    fixed; a read's states scored together; reads alike in all the scorer reads scored once, weighed by
    their number); F (the found-allele check scores the given graphs once per read); M (the read's key
    built once, the clock read only when tracing). Left out: tracing only the paths a reader reads (the
    budget charges each path's capacity), two M items that save nothing, and cut 4.
  - The review (round 2, Fable): no input that changes an output, a `--verbose` or `--trace` line, an
    error or a budget choice. Two test gaps (nothing pinned the read's start in N's grouping key; nothing
    kept the read-need test off the thread's pool) closed with tests only. Mutations: 24 of the author's
    25 fail a test (the 25th is the control the proof says changes nothing), and 7 of the review's 8
    (the 8th moves only the trace clock).
  - The gate on `s3a` (build 3: dcba8a94 plus the patch, sha256 283fb6c559e5b8c4, test lines added after
    it only) against `s2`: **0 differences on every arm**, the four whole logs included.
  - Memory (HG002 SV judge arm, 15,054 rows, 4 threads, one run each on this Mac): CPU 1,852 to 1,631 s
    (0.88), wall 1,001 to 908 s (0.91), peak memory 1,406 to 1,924 MB (1.37); the 13,473 data rows
    identical. The rise is N's one score table per state during `settle` (develop reused one); the budget
    counts neither. Within the operator's limit above (at most 2 times; 2026-11-16).
- 2026-11-16 and 2026-11-17, M4, the counter build (`m4`: develop 6ffde565 plus counters,
  `m4_final.patch` and `m4.rs`; measurement only, never merged). Added here on 2026-12-01: the results were
  not on this page before.
  - The counters, per programme run: the caller, the row's site type, the state's kind, the score's
    bucket, the band step that decided it, the band's cells and rows, the cells filled and walked. Per read
    of the read call: is its best score 0, and does the certificate at L = -6 or -8 settle its whole call
    with no full programme. Per row: the site type and the states. The site build's parts, timed. The
    counts go to the file that `GBCMS_M4_OUT` names; no output field and no log line changes.
  - The counters change no output: counters on and off give identical rows (local HG002 primary arm, 1 and
    4 threads; HPC ACCESS 20,000 x 1, 20,001 lines, and 5,000 x 9, 45,009 lines: 0 differ).
  - HPC, judge path (Gold 6348 nodes, 4 CPUs, one run each; jobs 11572627 and 11572629):

    | Cell | Counters off: wall / CPU / peak memory | Counters on | Read call's share of programme cost | Programme cost with no full programme, L = -6 / -8 | Reads with best score 0 |
    |:--|:--|:--|--:|:--|--:|
    | ACCESS 20,000 x 1 | 182 s / 684 s / 2,704 MB | 185 s / 715 s / 2,712 MB | 92.3% | 84.6% / 92.6% | 88.6% |
    | ACCESS 5,000 x 9 | 248 s / 945 s / 2,859 MB | 258 s / 985 s / 2,850 MB | 88.9% | 82.8% / 91.5% | 92.3% |

  - The bound check (one read in 16 scored again by the full programme): no state reached -6 in the full
    programme while a band decided it below -6 (0 of 122,422 states at 20,000 x 1; 0 of 4,083 at 5,000 x 9).
    The data agree with the premise of Theorem T.
  - Inside the site build at ACCESS: the read-need test is 51.5% and 61.3% of it, the read views 31.7% and
    21.8%.
  - Local (this Mac, 4 threads; 9 HG002 arms and the 35-row panel): the programme cost with no full
    programme at L = -6 is 24.3% to 70.2% per arm (the HG002 arms together, less the primary arm that the others overlap, 28.4%; the panel 35.8%). The SV
    arm is the largest: its deletions of 50 bases or more hold 409,054 scored reads, of which 11.3% have
    best score 0 and 2.7% are settled.
  - M2's reserved rerun (phase 1; IMPACT on Gold 6348 nodes, build `m1prof`; jobs 11572572 and 11572577):
    on the rules path, fetch and decode are 65.4% (20,000 x 1) and 81.5% (5,000 x 10) of CPU; on the judge
    path, the read call is 72.7% and 56.7%, and reads with best score 0 hold 85.7% and 84.4% of the
    judge's scoring clock.
- 2026-11-17, S3b's design (Opus; `scratch_kept/session_e9e65c2a_20261118/speed2/s3b/DESIGN.md` in the
  harness) stopped before code. The thread's 128 MB budget reads values that a certificate does not
  compute: the work space of the pool, and the kept path of every state. While the verdict cache's key is
  incomplete (F2), a changed budget choice can change a count. The fix is source fix B (F2-a: remove the
  verdict map), decided 2026-11-18 with D7: after F2-a, a speed change may change which entries the budget
  holds, while every output, `--verbose` line and error stays identical (`335-source-fixes.md` §8). The
  design's narrow option N1 (the certificate in the read-need test and the found-allele check only) is
  exact today, but it reaches only the site build's share of programme cost (7.7% at ACCESS 20,000 x 1).
- 2026-12-01, M4 again, on develop 03b4376e: RJ-36 (#447) had changed the judge since the first run.
  The counter build `m4b` is 03b4376e plus `perf/m4b/m4b.patch` (sha256 58ef63f9): the first build's
  patch, with two merge fixes for RJ-36's new `rules` argument. The baseline `dev03b` is develop
  03b4376e. Files: `plan670/perf/m4b/` in the harness.
  - The counts do not change. On the 10 local arms, every programme run, its cost and every settled
    share equal the 6ffde565 counts, cell for cell. Two kinds of figure move, and neither is the judge's
    work: the reads of the bound check (one in 16, counted per thread, so the order of bins on threads
    picks other reads), and the first reason of some unsettled reads (RJ-36's checks look at REF's
    alignment). So the HPC numbers above hold for develop today, and M4 needs no new HPC run.
  - The counters change no output. On every arm, develop, counters on and counters off give identical
    MAF rows. The logs differ only in the "Command:" line, which names the program's own path, and in
    the order of lines that 4 threads write.
  - The bound check finds a few states on HG002 SV only, in both builds: the full band scores at L or
    more while the deciding band is below L. At L = -6: 6 of 76,312 sampled states at SNV rows, 8 of
    44,438 at deletions of 50 bases or more. ACCESS has none. The S3b design already takes such a
    state's upper bound from the full band, and never takes the full band's score as the decided score
    (DESIGN §2, the bound lesson). No figure above changes.
  - Times and peak memory (this Mac, 4 threads, one run each, both lane slots held; not speed results).
    Wall s / CPU s / peak MB:

    | Arm (rows) | Develop `dev03b` | Counters on | Counters off |
    |:--|:--|:--|:--|
    | HG002 primary (680) | 3.95 / 11.64 / 165 | 3.30 / 11.73 / 165 | 3.52 / 11.23 / 161 |
    | HG002 insertions (720) | 16.61 / 29.04 / 280 | 16.25 / 28.98 / 299 | 17.01 / 28.37 / 277 |
    | HG002 short deletions (780) | 1.54 / 4.55 / 113 | 1.52 / 4.74 / 122 | 1.54 / 4.59 / 119 |
    | HG002 short insertions (780) | 1.61 / 4.83 / 115 | 1.61 / 5.06 / 123 | 1.52 / 4.75 / 116 |
    | HG002 deletions of 50+ bases (280) | 2.13 / 6.13 / 150 | 2.13 / 6.15 / 155 | 1.92 / 6.12 / 155 |
    | HG002 delins (400) | 1.93 / 6.17 / 123 | 1.90 / 6.12 / 125 | 1.84 / 5.95 / 126 |
    | HG002 tandem repeats (2,762) | 23.64 / 87.46 / 785 | 22.68 / 86.97 / 737 | 22.87 / 86.28 / 775 |
    | HG002 C246 (1,346) | 4.75 / 16.65 / 274 | 4.83 / 17.17 / 273 | 4.57 / 16.21 / 270 |
    | The panel (35) | 7.71 / 8.90 / 198 | 8.07 / 9.30 / 197 | 8.31 / 9.10 / 185 |
    | HG002 SV (13,472) | 917 / 1,655 / 1,904 | 991 / 1,685 / 2,007 | 978 / 1,693 / 1,730 |

    The first develop run on HG002 SV (908 s / 1,619 s / 2,438 MB) overlapped another session's release
    build (all cores, about 100 s), so the table gives the rerun. S3a on HG002 SV, beside the rerun: 919 s
    / 1,671 s / 1,867 MB. Peak memory on this arm moves from run to run (1,730 to 2,438 MB over five runs
    of three builds); develop and S3a agree, so RJ-36 did not move it.
  - The gate (`batch680/gate335.py`, 18 arms): the counter build `m4b`, its counters on, against develop
    `dev03b`: 0 differences on every arm (every field of every row; the four whole logs). Beside it, for
    information only, develop `dev03b` against `s3a` (develop dcba8a94 plus S3a, the same code as 6ffde565):
    differences on the count arms, the rules arms included, and in the whole logs. RJ-36 (#447) is the only
    code change between the two builds, so the next #335 builds are gated against develop 03b4376e or later.
  - **The next step, proposed from these numbers: S3b in the read call, after source fix B.**
    - The cells above 1.5 times the C++ tool are the deep ACCESS cells and the 9- and 10-BAM cells. At
      ACCESS 20,000 x 1 and 5,000 x 9 the read call is 92% and 89% of programme cost, and 85% and 83%
      of all programme cost needs no full programme at L = -6 (93% and 92% at L = -8). This confirms the
      premise of S3b's estimate (27-44% of the judge's CPU, §3.3, §3.7).
    - No other option reaches this cost. S3c's estimate is 6-7%. S5 cuts the fetch, which is a small part
      of the judge path at the deep cells (§1). N1 reaches only the site build (8% and 11% of programme
      cost at these cells).
    - Build the certificate to L = -8, not only -6. At ACCESS 20,000 x 1 the SNV reads settle at 89%
      (L = -6) and 97% (L = -8), but the insertion reads at 15% and 73%, and the deletion reads at 16% and
      70%.
    - The order: source fix B first (F2-a, decided 2026-11-18 as D6, with D7), on its own branch from
      develop; its prototype is `src_f2a` (6ffde565 plus `f2a_v2.patch`). Then S3b under D7. S5 is built
      and gated on 6ffde565; it lands in its own lane after source fix A (A7, decided 2026-11-18 as D5),
      rebased on develop and gated again. S3c comes after S3b, because both change the same set-up code.
    - HG002 SV stays slow after S3b: the certificate reaches 26% of its programme cost at L = -6. Its cost
      is the rows with deletions of 50 bases or more (409,054 scored reads, 11.3% with best score 0) and
      their site build (34% of its CPU). No #335 option targets this class; the speed floor's kit is IMPACT
      and ACCESS.

## 8. Cost log

- Research agents (2026-11-16): the scans and the fetch (Opus) 0.40 M tokens; the judge (Opus) 0.60 M; the
  outside survey (Fable) 0.22 M; the profiles (Sonnet) 0.16 M, blocked.
- Slips: the profile agent ran `ls -lO`, `xattr` and `grep` on Downloads before it understood the hang
  (each hung and was killed). The judge agent listed `hpc/out/` and `hpc/out/m1profJ/` with `ls` and
  `find` (no sample ID or BAM name in its transcript or report, checked by pattern); my brief did not
  carry the copy-back rule (LRN-20261116-002).
