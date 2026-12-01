# Reads that end inside a run beside the change: both views, DNA and RNA (#334, #333)

> Approved 2026-11-24 (operator: "Lets do both views"; "Approve it").
> One decision for the DNA check (`334-germline-check.md`, mechanisms 1 and 3) and the RNA judge
> (`333-rna-judge.md` §7, cause 1): one class, measured on every data type both plans reach.

## 1. The class

- **Which reads.** A read whose bases beat REF and fit the ALT, but end before the far end of a run (a homopolymer
  or a tandem repeat) inside or beside the change. Its bases also fit the same change with another run length, an
  allele nobody listed. Also the reads that do reach past the run and show another length.
- **Which evidence.** Only the base past the run's far end tells the ALT from its other run lengths.
- **Invariants.** 7 (count the given allele; judge bases, not placement), 2 (one quality contract: masked bases in
  the run), 1 (binning invariance: the windows and fetches grow).
- **Instance** (HG002, public, b37):

  ```
  REF     C TTTTTT TTTTTTTTTTTTT AGATG   C, then 19 T
  truth   C TTTC   TTTTTTTTTTTTT AGATG   8:120818709 CTTTTTT>CTTTC: CTTTC, then 13 T
  del+1   C TTTC   TTTTTTTTTTTT  AGATG   CTTTTTTT>CTTTC: CTTTC, then 12 T
  read 1  C TTTC   TTTTTTTTT|            ends after 9 T: fits the truth and del+1 alike, not REF
  read 2  C TTTC   TTTTTTTTTTTTT AGATG   reads past the run: 13 T, the truth only
  ```

  Each row run alone: the judge credits read 1 to both rows (14 of its 15 ALT reads at the del+1 row end inside the
  run); the rules path calls it depth only. RNA: the judge credits such reads at short pure indels and at SNVs at a
  run's end (`333-rna-judge.md` §7, cause 1: 110 of the judge-only credits).

## 2. What already touches it

- **Rules.** RJ-1 (a read ending inside a pure indel's tract is depth only), RJ-3, RJ-4 (a complex event counts
  exact carriers), RJ-6 (an indel's length is part of its allele), RJ-9 (later bases overturn a fit), RJ-23 (complex
  events read over equal windows, the event grown through repeats; under the judge at a 50 bp+ insertion, a read
  that ties the ALT with another allele must hold both windows, or it is depth only), RJ-27 (a pure indel's windows
  grow through the repeat its change lengthens or shortens: "other lengths of that repeat are other alleles a read
  must span it to tell apart"), RJ-33 (bases, not placement).
- **Code** (develop 6ffde565). Rules: `carrier.rs:1763` (`grown_event`: repeats the change touches, not a run the
  ALT and REF share). Judge: `judge/decide.rs:369` (`decide`, the margin over REF and the listed or found alleles),
  `judge/decide.rs:904` (`conclude_margin`), `judge/decide.rs:988` (the tie-window check, only where
  `site.long_insertion()`).
- **Rejected.** REJ-20261019-001 (keep AD exact: another unit count is partial evidence, never AD);
  REJ-20261016-001 (grow a pure indel's windows on both alleles, or not at all; chosen instead: only on the allele
  that holds its bases); REJ-20261006-001 (one deciding base is enough for ALT where no run lies). Corrected
  2026-11-24: the first draft gave REJ-20261016-001 as the chosen rule.
- **Plans and tickets.** #334 (`334-germline-check.md`), #333 (`333-rna-judge.md`), #331 (the judge as default).
- **Out of this class, measured beside it unchanged.** The judge's margin credit for a read one confident base from
  the ALT and two or more from REF (#334 mechanism 2), and the base partner's false ALT (not yet traced). Each gets
  its own page.

- **The field's practice** (survey 2026-11-24, sources at the default branches of that date):
  - Likelihood tools take View A only against their candidates: a read whose two best alleles score alike is left
    out of AD (GATK `AlleleLikelihoods.java:1276-1281`, 0.2 log10; Octopus `assigned_depth.cpp:71`; Strelka2's
    TOR, "insufficient indel breakpoint overlap"). None adds a run length nobody listed, so with one given ALT
    GATK's rule gives View B. GATK's reference model does test every indel length on the REF side
    (`ReferenceConfidenceModel.java:583-595`).
  - bcftools takes a soft View A: a short tandem repeat that reaches a read's end lowers its indel quality
    (`bam2bcf_indel.c:562-585`).
  - freebayes keeps such reads apart as partial observations (PAO, PRO; `Parameters.cpp:214-216`).
  - CIGAR counters take View B: the original C++ GetBaseCountsMultiSample counts a read whose aligned bases equal
    the ALT over the variant's span and never looks at the run (`GetBaseCountsMultiSample.cpp:1996-2014`); VarDict
    likewise.
  - RNA practice adds nothing: ASEReadCounter is SNP-only, and the RNA path reuses HaplotypeCaller's rule.

## 3. Options

Every option fixes mechanism 3: a read that reaches past the run and shows another length is never ALT (RJ-9).

- **A1, the window (both paths).** Every event's windows (complex, short pure indel, SNV) grow through each run
  inside or touching the change, to one base past its far end, on the allele that holds it, as RJ-27 grows a pure
  indel's own repeat. A read short of that base is depth only; one that reaches it with another length is another
  allele. Invariant 7: pass. Both paths read the same window. Conditions: 2 (what a run is: a unit of 1 to 6 bases,
  2 or more copies; the window's growth). Named limits: imperfect repeats; a run longer than any read leaves every
  read depth only.
  - **Scope chosen 2026-11-25** (operator: "Narrow, SNVs as an arm", after the review in §7). It amends no
    decided rule:
    1. Pure indels: RJ-27 as decided. The windows grow through the repeat the change lengthens or shortens, on the
       allele that holds its bases. A run on the other allele only is beside the change.
    2. Complex events (delins, MNV): through every run on either allele that overlaps the change, starts at its
       first base past it, or ends at its last base before it (RJ-23's "its event, grown through repeats").
    3. SNVs: no window, as decided.
    4. The SNV arm (A1+SNV), measured as its own option: an SNV's windows grow through the run its base lengthens
       or shortens, on the allele that holds it. It amends the contract "SNVs have no window" (C10 #157) only if
       chosen.
    4a. The MNV arm (A1+MNV), measured as its own option (operator, 2026-11-25: "can we test both to see the
       numbers?"): a plain MNP read (no indel at the block) is judged on the block alone, in both paths (RJ-4;
       `check_mnp`). Under the arm, an MNP whose block a run overlaps or touches reads the block and each such run,
       to one base past its far end, in both paths. It amends RJ-4 only if chosen.
    5. Only the windows grow, with the fetch and the rules path's guard reach that must hold them (invariant 1).
       The judge's site, guard and masks stay as on develop. In the rules path the whole-read placement, the RNA
       exon-edge test and the BAQ span follow the grown windows; the guard zone and the long-layout switch stay on
       develop's event (corrected 2026-11-25, after the review and the HG002 trace in §7). A complex event's window
       keeps its two flank bases past a grown run (RJ-4, RJ-23).
    6. **Form chosen 2026-11-26: A1 narrowed** (operator: "Ok lets go with A1 narrowed", after the §7 entries of
       23:41, 11:25, 11:39 and 12:36). The run-next rule (§7, 18:11) is depth only for a read that shows, at the
       first base past the event's run where the guard masks it, a confident base that goes on with the run, unless
       the read's confident base at Q (the first base where "one more unit of the run" and "the guard's change at
       the masked base" differ) shows the change. RJ-23's guard credit stays as decided. Why: A1 as built's extra
       false-ALT cuts (base partners 399 against 671, rules path, HG002 DNA) come from overriding RJ-23 next to runs,
       which is its own class (§7, 18:11); A1 narrowed misses fewer true variants on HG002 RNA (FN +18 against
       +46); on patients the two forms differ by 4 reads. The SNV and MNV arms are built on this form (labels
       snvn, mnvn). A1 as built (o334a1, `.so` 1e30c02b) is not measured further. This settles A1's form only;
       the choice between the faithful options followed on 2026-11-26: A1n, at every site (RJ-36; §7, 16:47 and
       18:42).
- **A2, the run's other lengths as candidates (judge; A1's window in the rules path).** The judge adds the run's
  lengths one unit shorter and longer as candidates; a read that ties the ALT with one is depth only (RJ-23's tie
  rule, at every site). A read past the run with another length falls to that candidate. Above the field's
  practice where our data can test it: masked bases inside the run are judged as a stutter model would. Invariant 7:
  pass. The paths can differ where bases are masked (named). Conditions: 3 (the run, the candidate lengths, the tie
  rule at every site). Cost: more candidates per site (the speed floor applies).
- **B, ALT (both paths).** A read whose bases beat REF and fit the ALT counts ALT, whether or not it reaches past
  the run; run lengths nobody listed or found are not candidates. Invariant 7: pass on "input taken as correct";
  open on "its own bases carry that ALT" (they carry the change, not the run's length). Amends RJ-27's base rule and
  RJ-3 for reads that beat REF inside a pure indel's tract. Conditions: 2 in the rules path (credit those reads; read
  the exact-carrier window on through the run). Named limit: a wrong-length input gets every such read of the true
  allele. The field's CIGAR counters and GATK with one candidate behave this way.
- **Considered, not proposed:** A with these reads kept as partial evidence (`partial_alt`), as freebayes and
  Strelka2 keep them apart. RJ-23 decided such a tied read is "depth only, not partial evidence"; built only if the
  operator asks.

## 4. Measurement, fixed before the runs

- **Per data type and path, by the patient oracle's and the truth sets' per-read labels:**
  1. false ALT at wrong-length rows (the del+1 partners; RNA's REF-by-truth rows at tracts), by label;
  2. ALT at true calls: oracle-ALT reads credited and missed, "either" reads credited;
  3. REF reads that end inside the run (the REF side);
  4. VAF at truth hets beside runs (HG002 DNA and RNA: mean |VAF − 0.5|).
- **Bars** (a build is a faithful option; the operator chooses between faithful options):
  - A1, A2: no "either" read credited ALT or REF in the class; no read past the run with another length ALT.
  - B: every "either" read that beats REF credited ALT; no read past the run with another length ALT.
  - Every option: rows with no run inside or touching the change unchanged in every field; binning invariance
    identical; the decided-rule contract tests kept, except those the option amends, each named to the operator
    with what it asserted before its expectation changes.
- **Data types and truths.** DNA WES: HG002 exome (GIAB; the del+1 slice on this Mac). DNA tissue: IMPACT tumour
  and normal (pat334, patient oracle). cfDNA: ACCESS duplex, simplex and standard, tumour and buffy coat (pat334).
  RNA: HG002 RNA (public; #333's truth runs and internal truth) and FORTE (#333's sets). Missing: WGS, long reads,
  a patient oracle for RNA, a spike-in of complex events beside runs (built if the options come out close).
- **What it cannot see.** Reads the oracle cannot label (unk); mechanism 2 and the base partner, unchanged.
- **HPC.** Per option: the pat334 arms and oracle (471 tasks each) and #333's FORTE runs. HG002 DNA and RNA on
  this Mac.

## 5. Budget and stop rule

Testing is not capped. Stop and go back to the operator on an output difference outside the class, on more
conditions than an option declares, or on a change of design or decision.

## 6. Work and models

Scripts first (the oracle, the reports). Sonnet builds each option on its own branch from develop 6ffde565, with no
measurement switch in shipped code. Opus reviews each build (is the defect in the instance or the mechanism; does
the option break an invariant). Fable for the tool survey.

Build order. Every option grows the rules path's windows through the run (A1 and A2 make a read short of it depth
only; B credits one that beats REF), so that part is built once, first, as A1's rules half. A1's judge half, A2's
judge half and B's rules change are then built from it, in parallel, each in its own worktree.

Read with the options (written down at the approval, 2026-11-24, before any build):
- Mechanism 3 is the rules path's. In the judge, a read past the run with another length falls to mechanism 2
  (unchanged), except under A2, where that length is a candidate. The bar "no read past the run with another length
  ALT" holds for the rules path in every option, and for the judge under A2.
- "Both paths read the same window" (A1): the judge holds the rules path's windows for the event (the event with its
  flank bases, RJ-4, RJ-23, RJ-27), grown through runs. So a read ending at the change where only a single base
  follows (run band 1) is covered by the flank bases. Under A2 a single base counts as a run of one unit: its
  candidates are that base deleted or doubled.

## 7. State

- 2026-11-24: draft; the tool survey is done (§2). Approved the same day.
- 2026-11-24 21:50: the shared part (A1's rules half) is being built (Sonnet, its own worktree, develop 6ffde565;
  every build shares the main checkout's `rust/target`: 29 GB of disk free).
- 2026-11-24 22:41: stopped under §5 and back to the operator. The shared build fixes 6:108243120 (rules AD 42 to
  15) and fails 62 existing tests (57 Python, 5 Rust). The Opus review sorts them: 35 intended by A1 as written,
  5 judge counts moved, 18 guard faults, 4 outside the class. Three faults, all mine or the build's:
  1. The growth sits in the shared event (`carrier.rs` `event()`), so the judge's guard, masks, BAQ span, fetch
     and the RNA exon test move with it. It belongs in a window-only extent.
  2. The brief said "on each allele"; §3 says "on the allele that holds it". The build grows on both.
  3. A1 as written amends decided rules that §3 did not name: RJ-27's growth (2026-10-16: only the repeat the
     change lengthens or shortens; a run on the other allele only is beside the change), RJ-1's window
     (2026-10-15), and the contract "SNVs have no window" (C10 #157). Its run (2 or more copies of a 1 to 6 base
     unit) takes doublets: on random sequence about 97% of SNVs and 69% of 1 bp indels grow.
- 2026-11-25 10:48: the operator chose the narrow scope, SNVs as their own arm (§3, A1). The shared part is rebuilt
  to it in the same worktree.
- 2026-11-25 11:22: the Opus review of the narrow rebuild. 10 existing tests fail (3 Python, 7 Rust):
  1. 4 Rust geometry tests are intended by scope item 2 (no reads move). They go to the operator before any change.
  2. 2 build defects. The whole-read placement (`whole_haps`) still reads `event()`, so test_carrier_window_balance
     [48>46] gives AD 96 against RD 95. The rules-side guard zone grows through runs, which amends RJ-23
     (2026-10-12) and turns AD 997 into 0 in locus_alleles (5 tests).
  3. Both builds started from origin/main (0f5c1f0b, the 6.7.0 release merge), 42 commits behind develop: an
     agent worktree's base (LRN-20261125-001, `git-conventions.md`). The judge's counts match develop's on 19
     cases.
  The builder now moves the change onto develop 6ffde565 and fixes both defects.
- 2026-11-25 11:35: the shared part on develop 6ffde565 (branch feature/334-a1-rules, uncommitted). Both defects
  are fixed. pytest passes (2,776, 11 strict xfails still xfail); `cargo test` fails only the 4 geometry tests
  above. On the HG002 slice (public; 1,402 delins rows and 3,466 wrong-length rows):
  - the sequence judge is identical on every row and field;
  - the rules path changes 113 and 177 rows, all complex: AD falls on 90 and rises on 8, and DP rises on some.
  A stricter window should not raise AD: an Opus check traces those 8 rows before the options are built.
- 2026-11-25 12:16: the trace of the 8 rows (Opus, `--trace` on both builds, each row alone).
  1. Build defect, 2 rows (5:161263177, 3:4872813). The long layout is keyed on the grown window (`long = short >
     LONG_EVENT`, carrier.rs:2060). A 70-base (GAA)n run pushes it past 50, so the hold falls to 16 bases from the
     right, and 11 reads that start inside the run count ALT. Fix: key the layout on develop's event.
  2. One correct rise (8:144652597): a read reads past the GGG run.
  3. 4 false rows: each new ALT read's one telling base past the run is below the quality gate (Q13-16), so it fits
     the false row and the truth alike and counts on length alone. §1 names masked bases in the run as part of the
     class: a decision for the operator.
  4. 5:172625915: the run lies on the longer allele, past the shorter allele's window. RJ-23 reads the longer
     allele on only as far as a read reaches, so a read inside that run counts ALT. A named limit under the chosen
     scope, counted in the measurement.
  5. Of 55 sampled reads that left ALT, 36 end inside the run and 18 reach past it but stop before the two flank
     bases a complex event's window keeps (RJ-4, RJ-23), as on develop for every complex event.
  - The RNA exon-edge test and the BAQ span must follow the grown windows in the rules path. Otherwise a grown
    window can read into an intron, and a read's own gap in the grown part loses its BAQ sparing. Scope item 5 is
    corrected: they follow the windows in the rules path, measured on RNA.
  - The 4 geometry tests: changes found that keep each point (575 lib tests pass on a scratch copy). One changes an
    asserted literal with its fixture. They go to the operator.
- 2026-11-25 12:25, the operator's two answers:
  1. "Approve all 4" test changes: the contexts GGACTAGTACGA and GGACTTTACAGACGTCAG (literal ACGCC to ACGCA), seed
     38, and the flank-choice test's own extent read with `event_for_windows`.
  2. "Depth only": under A1 a read holds a grown window only when its base past the run is confident (at or above
     the minimum quality, not N). Only grown runs change. A1's judge half holds the same rule.
  The builder now fixes the layout key, the exon edge and the BAQ span, adds this rule, and applies the 4 changes.
- 2026-11-25 13:40: the fixes are in (pytest 2,778 pass, `cargo test` 576 pass, clippy clean). HG002 rerun:
  - the judge is identical on all 4,868 rows;
  - the long-layout rows no longer rise;
  - 3 rows still rise (7:100360042, 9:125617391, 19:45452269). 5 reads go from depth only to ALT, 3 of them behind
    junk left clips, starting inside the run. Their only bases that tell REF from ALT are below the quality gate.
  The builder now traces the cause and fixes it. The rise at 5:172625915 is the named limit (§7, 12:16, item 4).
- 2026-11-25 13:48: one cause fixed. The placement from the other flank weighed grown bases that lie in a junk
  clip; grown bases now give no placement evidence (`Windows.grown`). pytest 2,779 pass, `cargo test` 576 pass.
  Two reads still go from neither to ALT (7:100360042, 19:45452269). Each fits REF and ALT alike once its masked
  bases are left out. 8:144652597 falls to AD 111 (develop 114). An Opus audit now sorts every read whose call
  moved on HG002, and traces each unexplained move to its line.
- 2026-11-25 14:20: the audit (Opus). 2,580 reads moved on 482 rows; at least 2,446 (about 96%) as the scope
  intends. The rest come from four mechanisms, each a place where the grown span reaches a decision other than
  "does the read hold the window":
  1. the hold grows past the run plus two flank bases (`shared_past` from the grown end): 73 true calls lost;
  2. the masked-base check reads the base through the CIGAR, not the reading (misses clip bases and own indels);
  3. left growth moves the reading anchor across the read's own indel or clip;
  4. a sibling that is depth only for its grown run no longer blocks REF (RJ-25's tie rule).
  The geometry itself and the masked-base rule are sound. The builder now fixes all four. The audit runs again
  after.
- 2026-11-25 15:00: the four mechanisms are fixed. The shared part (A1's rules half) on HG002, against develop:
  - the judge is identical on all 4,868 rows;
  - in the rules path only complex rows change: the wrong-allele set 228 rows (216 delins, 12 MNV; AD down on 18,
    up on 1), the delins set 134 rows (AD down on 114, up on 1);
  - the two AD rises are 5:172625915 (the named limit) and 19:45452271 (one read; two checks found it correct);
  - 8:144652597 falls to AD 111 and RD 142 (develop 114 and 148): reads that end in the run leave both alleles.
  Not yet traced: 41 reads that move from neither to partial (no AD effect) and the reach of the guard. The review of
  A1's judge half traces them. The shared part is saved as a patch. Four builds start on it, in parallel (Sonnet):
  A1's judge half, A2's judge half, B's rules change, and the SNV arm (rules path, merged with A1's judge half
  later). Each gets an Opus review before any measurement.
  Open conflict for the operator: clarification 2 makes the judge hold the flank bases at every site, also at rows
  with no run (band 1). The bar "rows with no run unchanged" (§4) then fails for A1's judge half. The review counts
  those rows first.
- 2026-11-25 15:01: the operator: "Measure first". A1's judge half keeps the flank bases at every site, as
  clarification 2 says. The build reports the rows with no run that change, apart from the rest, with the reads
  that move. The operator then chooses between every site and only rows with a run.
- 2026-11-25 15:40: two builds are in (not yet reviewed).
  - A1's judge half (Sonnet). The judge now holds the rules windows at every site except long insertions, 50+ bp
    deletions and delins cores, which keep RJ-23 and RJ-24. On HG002 against develop's judge: the wrong-allele
    set 509 rows (AD down on 108), the delins set 397 rows (AD down on 369); AD never rises. Wall time unchanged.
    Rows with no run: 0 of 9 change. Rows where a run lies only inside the change: 19 change, only through the
    two flank bases; almost none of the moved reads reach the base past the change. 4 existing tests fail, all
    from "a read short of the window is depth only" (reads ending inside a delins; reads ending on an MNP
    block's last base). The rules path equals the shared part except on 32 MNV rows that the rules path routes
    to the judge (checked: rules equals judge on those rows in both builds).
  - The SNV arm (Sonnet), rules path only. The run definition (doublets included) gives windows to 371 of 423
    HG002 SNVs (88%; GRCh38 v5.0q truth over a chr1-3 slice). On those rows AD falls 9.5% and RD 9.8% against
    the shared part; the 52 SNVs with no run are unchanged; the judge is unchanged. 7 existing tests fail, all
    from "SNVs have no window", one of them a strict xfail (#409) that now passes.
  - A hazard found: the shared Rust target can hand one worktree another worktree's build. The builds now touch
    their sources before every build, and each `.so` hash is checked against the others.
  An Opus review of A1's judge half runs now; it also traces the 41 partial moves left from the shared part.
- 2026-11-25 15:46: B is in (Sonnet; not yet reviewed). In the rules path a read short of the grown window now
  counts by its bases: the build holds the event's own window plus two flank bases, cut to where the read reaches
  inside the growth, and drops develop's shared-bases extension for these rows. The judge is identical to develop
  on all 4,868 rows. Rules path on HG002 against the shared part: the wrong-allele set 498 rows (AD up on 97, down
  on 0), the delins set 339 rows (AD up on 248, down on 2); REF rises too (1:117122288 RD 92 to 163). Every changed
  row has a run touching the change. 19 Python and 4 Rust existing tests fail, among them RJ-4 and RJ-23 cases
  (reads ending where the alleles still agree: (0,0) to (6,6)). Open, by the builder: a read that starts inside a
  left-hand run follows the aligner's placement, and one with a single mismatch counts REF. An Opus review runs
  now. The SNV arm's review also runs.
- 2026-11-25 15:51: A2's judge half is in (Sonnet; not yet reviewed). It fails the gates: 15 Rust and 22 Python
  existing tests fail. The judge adds one-unit-shorter and one-unit-longer candidates for each run the change
  touches (a single base counts as a run of one unit): 3.6 per site on the wrong-allele set, at most 17. On HG002
  against develop's judge: the wrong-allele set 596 rows (AD down on 103, never up; partial_alt down on 441 rows,
  3,761 reads), the delins set 393 rows (AD down on 354). The truth row 8:120818713 goes AD 40 to 23, equal to the
  rules path; its del+1 row goes AD 15 to 1. The rules path equals the shared part in every field. The judge takes
  about twice the shared part's time (whole-second timing on a loaded machine). Ties the builder could not explain:
  reads reaching 17 to 120 bases past the change at 12:123343571, 7:99507353 and 21:34050940. An Opus review runs
  now, with a clean timing.
- 2026-11-25 16:10: the review of A1's judge half (Opus). Per read on 31 HG002 rows, 0 of 1,306 credited calls miss
  the window or carry a masked telling base. Of 677 moved reads, 473 move as the rule says; 134 end or start
  inside the event (clarification 2: a read short of the window is depth only, at every site); 20 sit behind junk
  clips the judge leaves unplaced; 2 miss by one low-quality end base the alignment leaves out. The builder's split
  of the "run only inside the change" rows was wrong: there, 22 of 25 moved reads end inside the event, and only 3
  fail on the two flank bases alone. Defects, now in a fix round (Sonnet):
  1. padded SNVs (a same-length row with padding, one base changed) got a grown window, in the judge and, through
     the rules path's judge routing (RJ-25), in the rules path (32 rows);
  2. the judge held the block, flank bases and grown run at plain MNPs, where the rules path reads the block only
     (`check_mnp`; RJ-4 counts only MNP reads with an indel at the block as complex): this failed 3 kept-base tests;
  3. the judge's window dropped the RNA exon-edge layout;
  4. minor: a telling column with no placed base was read as confident; "holds the window" differed from the rules
     path by one end base.
  The fix keeps plain MNPs as decided (block only) in both paths, since the scope amends no decided rule. Open for
  the operator: the class reaches plain MNVs beside runs too, and the narrow scope does not cover them. The 41
  partial moves left from the shared part could not be reproduced: the audit's logs give 189 reads on 26 rows, and
  partial_alt rises by 30 on 13 rows, with AD unchanged. They set only the "nearby" flag: event bases in a soft clip
  under a right-grown window (plausibly intended), and, at 1:25780892, a left-grown window crossing each read's own
  2-base insertion (another allele of the ALT's length).
- 2026-11-25 16:20: the review of the SNV arm (Opus). Fetch and guard reach hold (binning invariance identical);
  the 52 rows with no run and the judge are unchanged. Per read on 370 rows, 1,422 calls move; 37 the rule does not
  explain. The AD loss (9.5%) splits: doublet-only rows 11.8%, doublets plus 2-copy runs 50.9%, homopolymers of 3
  or more 22.8%, longer repeats 26.3%; a masked telling base gives 35% of it. Defects, now in a fix round (Sonnet):
  1. a read carrying the SNV and a listed neighbour in the grown run or flank was dropped (chr1:162767066 AD 40
     to 2 with every truth row listed; the judge gives 42);
  2. the sibling contest by bases ran for grown SNVs, so a listed MNV took the SNV's readers (RJ-28);
  3. soft-clip bases counted as ALT for SNVs (9 reads);
  4. judge-routed SNVs kept the arm's flag, so other rows' sibling checks moved;
  5. reads not holding the SNV became partial (10 reads);
  6. the near end of a run ending at the SNV was not a telling point;
  7. the brief's geometry (two flank bases on both sides) lost 79 reads the class does not need: the fix uses the
     plan's "one base past the far end" and no flank on a side with no run.
  The HG002 SNV check now lists every truth row in the slice, SNVs and indels.
- 2026-11-25 16:25: A1's judge half after its fix round (Sonnet). Padded SNVs grow no window (an MNP event grows
  only when more than one of its bases changes; `$SP/a1_shared_v5_delta.patch`, for every option); plain MNPs get
  no judge window, as decided; the judge's window takes the rules path's exon-edge layout; a telling column with
  no placed base reads the next aligned base, as the rules path does. Checked on HG002: the rules path equals the
  shared part in every field; the judge changes only delins rows (the wrong-allele set 453, AD down on 85; the
  delins set 396, AD down on 367); MNV and padded-SNV rows are identical to develop. pytest: 1 existing test fails
  (reads ending inside a delins, clarification 2), unedited. Wall time unchanged. Limits found: the sequence judge
  refuses RNA mode, so the RNA measurement of A1 is its rules half only; a leftover end base the alignment leaves
  out, if confident, still misses the window.
- 2026-11-25 16:30: the review of B (Opus). A credited read still beats the other allele by a confident base over
  the windows it is judged on; no read past the run with another length is ALT; 1:117122288's REF rise is all REF
  reads that pass. B's named limit shows at row level: 7:99507353 truth TT>G AD 17 to 72, wrong TTT>G AD 7 to 62.
  Defects, now in a fix round (Sonnet), which narrows B to what the class needs (only the run part is relaxed):
  1. the cut to a read's reach anchored a read starting inside a left-hand run at its aligned start, so the
     aligner placed it: 10 reads credited REF though their bases favour ALT, 16 though they fit both, 12 ALT lost;
  2. the relaxed hold dropped RJ-23's shared bases past the event that are not the run: 46 truth-row and 20
     wrong-row credits fit another (substitution-only) allele outside B's named limit;
  3. cut reads lost the RJ-23 masks.
  Tests B broke that are not its named amendments (RJ-23's shared bases, the long allele holding the short window
  whole, masked repeats, mFSD classes, reads ending inside the event) should pass again after the fix.
- 2026-11-25 16:31: the operator, on plain MNVs beside a run: "can we test both to see the numbers?". A1 stays
  block-only at plain MNPs; the MNV arm (§3, A1 scope item 4a) is built on A1 (Sonnet) and measured beside it.
- 2026-11-25 16:35: the review of A2's judge half (Opus): it fails, and the stop rule (§5) applies. In the class
  it does what it should: of 1,030 moved reads on 14 sites, 888 fit the ALT and a candidate exactly, 76 go to a
  winning candidate, 0 are unexplained; 8:120818713 AD 40 to 23, its del+1 row 15 to 1. Outside the class:
  1. the tie test (decide.rs:924-926) asks only whether the ALT or REF scores within the margin of a candidate, so
     a read one confident base from the ALT (score -4) ties a candidate one gap away (-7): confident full-span
     reads go to depth only (45 of 1,105 ties), and 758 of 792 partial reads that tell a third allele lose it
     (partial_alt 187 to 1 at 8:145151665);
  2. a candidate takes the ALT's margin before RJ-28 runs: MNP carriers with REF's base at one changed base go
     from partial to depth only;
  3. pure-indel candidates come from runs inside the indel's own bases, not RJ-27's repeat (a 39 bp insertion
     gets 24 candidates, the cap);
  4. pure indels get no single-base candidates;
  5. rules changed without being named: RJ-24 (50+ bp deletions get candidates), RJ-23's long-insertion tie, the
     contig-edge warning.
  Candidates per site: mean 6.5, at most 24 (34 sites at the cap), not 3.6. Speed, 3 runs each on a loaded
  machine: 1.8x (wrong-allele set) and 2.4x (delins set) develop's wall time, and 2.0x its memory, against the
  speed floor. 22 Python and 15 Rust existing tests fail. Back to the operator: fix A2 once and time it again, or
  drop it.
- 2026-11-25 16:56: the SNV arm after its fix round (Sonnet). A read whose own indel is a listed row's, sliding in
  the run, is judged on the SNV base alone; grown SNVs keep develop's sibling handling; the rule applies only when
  the SNV base is aligned, confident and not N; judge-routed SNVs take no window; both ends of a run are telling
  points; one base past each end of the runs' union (a side no run reaches keeps one base, so a longer run there
  is not ALT). HG002 with every truth row in the chr1-3 slice listed (571 SNVs, 136 others): the rules path changes
  459 SNV rows (AD down on 407, up on 0) and no other row; the judge is unchanged. Grown rows: AD -8.5%, RD -9.0%.
  Share of the AD loss: doublet only 14.9%, doublets plus 2-copy runs 42.2%, homopolymers of 3 or more 26.6%,
  longer repeats 16.2%. Per read: 1,645 moved, 0 the rule does not explain; masked telling base 840, short of the
  window 776. The review's examples recover (chr1:162767066 AD 36, against 40 on develop and 2 before the fix).
  2 existing tests fail: "SNVs have no window" (the arm's amendment) and the #409 strict xfail, which passes by
  accident (an SNV in a run). Limit: a listed indel is matched by length and sliding position, not by bases.
- 2026-11-25 16:59: the operator, on A2: "Fix once, re-time". One fix round (Sonnet): a candidate changes a call
  only by a tie the read's confident bases cannot break (depth only) or by a win over every class by the margin;
  otherwise the decision runs as on develop. Pure-indel candidates come from RJ-27's repeat only; RJ-24, RJ-23's
  long insertions and the contig edge stay as decided. Then a clean timing, interleaved with develop and the
  shared part. If A2 fails the speed floor after that, it is dropped.
- 2026-11-25 17:06: the MNV arm is in (Sonnet; not yet reviewed). Of 1,048 HG002 MNV rows, 932 have a run
  touching the block (58 are padded SNVs, 11 have no run), yet only 28 change in the rules path (AD down on 5,
  17 reads; RD down on 19, 109 reads; none up) and 21 in the judge (AD down on 7, 21 reads). The 11 no-run rows and
  the padded SNVs are unchanged; wall time unchanged. Departure from the brief: a left side with no run keeps one
  anchor base. It also grows the judge's guard scan for these rows, which scope item 5 keeps as on develop. 24 new
  existing-test failures, among them whole-carrier losses beside a germline deletion near the block ((0,40) and
  (40,0) where (40,40) is wanted), `--rescue-mnp` and RNA cases: an Opus review classifies them now.
- 2026-11-25 17:40: the review of the MNV arm (Opus). Binning invariance holds; no MNV row outside the class
  changes. Of the 24 test failures, 3 follow from the arm's rule and 21 from defects. The worst:
  1. with no right flank where only the left side grew, reads of another allele one base past the block count ALT
     (7:100371474 AD 2 to 240 with its neighbours left out; 359 such reads marked ALT in the full run);
  2. the telling check ignores the guard's masks, so a guard-masked telling base lets other-length reads count ALT;
  3. the exact-carrier rule's one forgiven shared-base substitution can fall on the telling base, so a read one
     unit longer ending there counts ALT (invariant 7);
  4. a background germline deletion at the anchor or telling base loses a whole haplotype ((0,40));
  5. the judge-guard change makes recurring indels next to the block stop being background;
  6. routing every read to the exact-carrier rule drops component carriers' partial evidence and breaks
     `--rescue-mnp` (RJ-25, RJ-28).
  The cause of most is my brief: it routed every read of such a row to the window rule. The fix round (Sonnet)
  keeps develop's MNP path for every read and adds the window as a gate on its REF and ALT calls, as A1's judge
  does; the judge's guard stays as on develop, and in the judge a read past the run with another length falls to
  the margin rule (A1's named limit). Defects 2 and 3 may sit in A1's rules half too: a check (Sonnet) runs them
  on delins and pure indels now.
- 2026-11-25 17:45: the check (Sonnet, synthetic, develop against A1, both paths). The guard-masked telling base
  is A1's defect too: when 12 reads carry an SNV at the telling base, the guard masks it, and 6 reads one T longer
  that end exactly there count ALT (AD 33 where 27 is right), for a delins and a pure insertion, in both paths; A1
  equals develop there. Without the mask they are not credited. The forgiven substitution on the telling base does
  not show for delins (MNP-specific). A fix round (Sonnet) makes a guard-masked telling base masked in both paths
  (the operator's "depth only" rule), as a delta for every option.
- 2026-11-25 17:52: B after its fix round (Sonnet). A read starting inside a left-hand run is placed by its bases,
  not its aligned start (REF credits that favour ALT 10 to 0; ALT lost through the cut 21 to 1); RJ-23's shared
  bases past the event are kept where develop reads them; only a read that stops short of the grown event's far
  end gets the relaxed hold; the masks stay. Every non-amendment test passes again; 9 fail, all B's named
  amendments (the run-window contract ×4, the "C>TA run10" spec cases ×5); `cargo test` 579 pass; binning
  invariance holds. HG002 rules path against the shared part: the wrong-allele set 417 rows (AD up on 82, down on
  0), the delins set 318 (AD up on 279, down on 0); the judge identical. Open: 46 new ALT credits (34 truth-row,
  12 wrong-row, of 1,644) still fit a substitution-only allele outside B's named limit, down from 66
  (16:1021001, 8 reads).
- 2026-11-25 17:59: A2 after its fix round (Sonnet). The counts are now faithful: no output difference outside the
  class; candidates enter only by a tie the read's confident bases cannot break or by a win by the margin; RJ-24,
  RJ-23's long insertions and the contig edge as decided; 1 existing Python test fails (the delins test shared
  with A1) and 11 Rust tests (6 count state graphs, 3 have carriers ending inside a run beside the change, 2 test
  helpers that compare against unscored candidates). HG002 judge against develop: the wrong-allele set 311 rows
  (AD down on 96, partial up on 84), the delins set 380 (AD down on 353); the rules path equals the shared part.
  Candidates: mean 5.4 and 4.7 per row, at most 47 (cap raised to 64, never reached). Speed, 5 interleaved runs
  under the build lock: 1.9x (7.31 s against 4.01 s) and 2.1x (3.16 against 1.50) develop's wall time, 2.2x and
  2.4x its memory. The time sits in the graph programme itself, so more states cost more time. Memory rises above
  2x and buys no time, so A2 fails the speed floor; as set at the operator's "Fix once, re-time", it is dropped
  from the measurement. Its build ($SP/a2j_v2_full.patch) and HG002 runs (d334/runs/a2j*) are kept. (2026-12-01:
  the scratch patch is gone; A2's code is kept as d334/patches/wt_334-a2j.patch, from its worktree, on 6ffde565.)
- 2026-11-25 18:11: A1's telling-base fix (Sonnet) changes the design, so it stops for the operator (§5). The
  five wrong check cases now give (12, 27). The brief's premise did not hold: there the event already holds its
  run, so no telling base exists for the guard to mask. The fix adds a rule instead: at the first base past the
  event's run, where the guard masks it, a confident read that shows a base that goes on with the run is depth
  only, in both paths. Gates: 1 Python test fails (the delins test shared with A1), `cargo test` 577 pass,
  clippy, ruff and black clean; `.so` 1e30c02b, its own. HG002 against A1 before the fix (cmp_rows): 5, 2, 1
  and 1 rows move; the report's 10:37690930 did not move. Outside the class: on the wrong-allele set, 3 rows
  lose almost all ALT (8:145151666 187 to 2, 16:18865325 67 to 0, 16:28903765 19 to 0). Their reads span the
  run and carry the truth allele, which differs from the row's ALT at one base beside the deletion; develop
  counts them through RJ-23's guard (a change that recurs beside the event, tolerated on the ALT fragments).
  The rule overrides that only where the changed base goes on with a run, so it fixes part of another class.
  On the delins set, 8:121518866 (a truth row) loses 1 ALT and 3 REF reads: they show T or no base at the G
  past a 14-T run, where about 8 of 50 reads show T (noise at a long run's end, not a germline change); two of
  them span past it and their later bases are not the longer run. Open, a class of its own: RJ-23's guard
  credits a read whose truth allele differs from the row's ALT at a base beside the event (page later).
- 2026-11-25 18:31: the MNV arm after its fix round (Sonnet). Plain MNP reads take develop's `check_mnp` again;
  a gate over the block, each run beside it and the telling base decides held REF and ALT reads only (holds,
  depth only, or another allele); no substitution is forgiven on the run or the telling base; a germline
  deletion at the anchor or a telling base holds, as on develop. Gates: 4 Python tests fail (the 3 kept-base
  read-end tests the arm amends, and the delins test shared with A1), `cargo test` 578 pass, clippy, ruff and
  black clean; `.so` e6f4d995, its own. HG002 against A1 with the telling-base fix (cmp_rows): the rules path
  changes MNV rows only (wrong-allele set 20, AD down on 5; delins set 0). The judge changes 21 MNV rows (AD
  down on 7). By design, an MNV row's read that ends 1 to 3 bases past the block, short of the run's telling
  base, is depth only. Defect found in the check: the arm's judge files lack the telling-base fix's judge
  half, so its judge path equals A1 before the fix on 3 delins rows; the fix's final form goes in after the
  operator's decision on it.
- 2026-11-25 22:43, the operator's two answers:
  1. A1's run-next rule: "i would like to know number both ways before and after narrow". A1 as built stays
     (worktree and `.so` 1e30c02b unchanged); the narrowed rule is built beside it (Sonnet, label a1n): the rule
     fires unless the read's confident base at the first base that tells "one more unit of the run" from "the
     guard's change at the masked base" shows the change. Both are measured everywhere; the operator then
     chooses. The SNV and MNV arms take the chosen form after that.
  2. B: "we sould measure now", with the 46 unexplained credits as an open gap.
  Measurement now: develop, A1 as built and B on HG002 DNA on this Mac (the del+1 tree with the patient oracle,
  and the full row sets; Sonnet); the HPC batch for A1 and B is prepared on this Mac (Sonnet) and shown to the
  operator before it is submitted. HG002 RNA runs on HPC, where its BAM is, not on this Mac as §4 says.
- 2026-11-25 23:05: HG002 DNA, develop, A1 as built and B (Sonnet; `d334/m334/report.md`; a build is added with
  `m334/bin/m334_add.sh <label> <gbcms> <sha>`). Checks: develop's rerun equals the earlier oracle table in all
  1,957 cells and every earlier MAF in every field; each `.so` the same at start and end; 0 count-relation
  failures on 12,244 rows per build. On the 418 del+1 rows, each set alone, with the oracle (rules / judge):

  | Measure | develop | A1 as built | B |
  |:--|--:|--:|--:|
  | del+1 partners, false ALT reads | 1,032 / 1,189 | 811 / 706 | 1,222 / 1,189 |
  | of them "either" | 270 / 619 | 249 / 186 | 608 / 619 |
  | del+1 rows with ALT 2+ | 115 / 108 | 105 / 75 | 136 / 108 |
  | base partners, false ALT reads | 726 / 1,483 | 399 / 932 | 737 / 1,483 |
  | true calls, oracle-ALT reads missed (of 17,408) | 1,402 / 27 | 1,835 / 1,788 | 822 / 27 |
  | true calls, "either" reads credited | 797 / 2,368 | 711 / 733 | 1,373 / 2,368 |
  | true calls, REF reads ending inside the run | 562 / 2,055 | 403 / 424 | 1,024 / 2,055 |
  | gdelins hets (270), mean abs(VAF − 0.5) | 0.136 / 0.116 | 0.140 / 0.138 | 0.117 / 0.116 |

  B's judge equals develop's on every row. The bar "rows with no run unchanged" holds (0 of 11 such rows change)
  but tests little: with doublets counted, every delins row and tree row has a run. Not yet explained: A1's judge
  misses 1,761 more oracle-ALT reads than develop's (27 to 1,788).
- 2026-11-25 23:06: the HPC batch for B (o334b) and A1 as built (o334a1) is staged on this Mac and dry-run (Sonnet;
  `hpc/stage/batch_334opt.md`). Per option: a Linux build, the extension checked against dv6ff and the other
  options, then the pat334 arms with traces and the oracle (471 + 471 tasks and a sum), HG002 RNA rules (30
  tasks) and FORTE rules (#333's g333 set, 250 tasks and its aggregate). Each option writes its own run folders
  and reads the prep, chunks and pile-ups in place (no copy inside HPC): `pat334_arms.sbatch` and
  `pat334_oracle.sbatch` take an optional prep label, `g333_agg.py` a pile label; the old calls give the same
  output in the dry run. Only aggregates come back from patient data. An Opus trace of A1's extra missed ALT
  reads runs now. The batch waits for the operator.
- 2026-11-25 23:35: A1 narrowed (Sonnet; label a1n, `.so` dc87c364, its own; `$SP/a1n_delta.patch` against A1 as
  built). The run-next rule now fires unless the read's confident base at Q, the first base where "one more unit
  of the run" and "the guard's change at the masked base" differ, shows the change. Gates: 1 Python test fails (the
  delins test shared with A1), `cargo test`, clippy, ruff and black clean; 20 new tests in both paths (the five
  check cases still (12, 27); reads that show the change at Q (12, 33)). HG002 against A1 as built: 5 rows move,
  all among the 5 the rule moved, each back toward A1 before the rule (8:145151666 AD 2 to 185, develop 187;
  16:18865325 0 to 65, 67; 16:28903765 0 to 18, 19; 17:10555061 and 10:17204247 to A1 before the rule); the delins
  set is identical. The truth row 8:121518866 keeps its loss (RD 20 to 17): its reads' bases at Q are below Q20.
  Of 210 guarded sites, 155 have no Q inside the window, so the rule stays broad there. Staged for HPC as o334a1n
  (tarball fa2f268d).
- 2026-11-25 23:36: why A1's judge misses 1,761 more oracle-ALT reads (Opus). The oracle scores only the call and
  the two partners, so it is blind to a run one unit longer or shorter and to a change in a flank base. 1,330 of
  the reads are depth only in develop's own rules path too: the judge now holds the rules windows. By cause:
  1,124 end inside the grown run (all fit the longer run as well: A1 is right); 141 start inside the event (A1 is
  right, RJ-4); 249 read only the first flank base past the run (220 tell both run lengths; scope item 5's two
  flank bases drop them); 204 have the telling base below Q20 or N (200 tell both run lengths by later confident
  bases; the "Depth only" rule as written drops them); 20 short of RJ-23's shared bases; 13 flank bases at a site
  with no run (clarification 2, still open); 8 ALT bases behind a soft clip (a limit, `decide.rs:890-905`;
  develop's rules path drops them too); 2 the run-next rule (A1 is right: 14 T, not the ALT's 13). No group is
  a defect except the soft clip. The rules path's extra 433 have the same causes.
- 2026-11-25 23:41: HG002 DNA, A1 narrowed beside A1 as built (`m334/report.md`; `.so` dc87c364 at start and end;
  0 count-relation failures). Rules / judge:

  | Measure | develop | A1 as built | A1 narrowed | B |
  |:--|--:|--:|--:|--:|
  | del+1 partners, false ALT reads | 1,032 / 1,189 | 811 / 706 | 826 / 706 | 1,222 / 1,189 |
  | base partners, false ALT reads | 726 / 1,483 | 399 / 932 | 671 / 1,204 | 737 / 1,483 |
  | of them SIB (reads carrying the truth) | 521 / 1,144 | 239 / 747 | 511 / 1,019 | 520 / 1,144 |
  | true calls, oracle-ALT reads missed | 1,402 / 27 | 1,835 / 1,788 | 1,835 / 1,788 | 822 / 27 |
  | true calls, "either" reads credited | 797 / 2,368 | 711 / 733 | 711 / 733 | 1,373 / 2,368 |

  The narrowing changes nothing on the true calls. It gives back RJ-23's guard credits: reads that carry the truth
  and read past the masked base count ALT for a false allele one base from the truth (272 reads in each path on
  the base partners; the three wrong-allele rows of 23:35). So A1 as built has fewer false ALT reads, by
  overriding RJ-23 next to runs (the open class of 18:11); A1 narrowed keeps RJ-23 as decided.
- 2026-11-26 11:02: the operator: "Yes, all three". Batch 334opt on HPC (ledger 11:02 to 11:25): builds o334b (B),
  o334a1 (A1 as built), o334a1n (A1 narrowed), extensions f37c2e7f, e761c591, 95039bc4, all apart from dv6ff's
  f763393a. Rules path only for RNA (the judge refuses RNA in these builds).
- 2026-11-26 11:25: RNA results, against develop's dvR (same commit 6ffde565; 0 count-relation failures).
  HG002 RNA (`score_hg333.py`, 523,342 rows in every arm; develop reproduces FN 1,510 and FP2 5,077):

  | Change against develop | B | A1 as built | A1 narrowed |
  |:--|--:|--:|--:|
  | truth-ALT rows with ALT 0 at depth 10+ (FN) | −5 | +46 (INS +37, DEL +6, DELINS +3) | +18 (INS +10, DEL +6, DELINS +2) |
  | truth-REF rows ALT 1+ / 2+ (FP) | +4 / +1 | −31 / −23 | −9 / −4 |
  | ALT reads on truth-REF rows | +7 | −412 | −212 |
  | ALT reads on truth-ALT rows | +1,089 | −2,780 | −1,723 |

  FORTE (g333agg, 43 patients, aggregates): het carriers FN 1,762 in every option (develop 1,762), and the ref
  and sd sets unchanged. The wrong set (expect ALT 0): ALT reads at depth 10+ develop 25,733, B +31, A1 −221,
  A1n −187; rows ALT 1+ 7,312, B +10, A1 −45, A1n −24. The edge set (no truth) ALT reads B +738, A1 −200, A1n −43.
- 2026-11-26 11:25: the no-run bar on HG002 RNA (`$SP/rna_norun.py`, m334_report.py's run test on GRCh38): 0 of
  450 no-run rows change in every option. **Outside the class (stop rule):** SNV rows change, though no build has
  an SNV arm. A1 and A1n: 6 SNV rows (2 counts, 4 antisense depth only), all within 10 bases of a changed indel or
  complex row. B: 90 SNV rows (64 counts, 26 antisense depth only), 78 within 10 bases and 8 within 50; 4 are
  207 to 371 kb from any changed row (10:93702531 G>A and G>C, 11:117215716 T>A and T>C): antisense depth 1 and 3
  in develop and in A1, 0 in B, at total depth 0. BH q-values (asjd_qval) also move at 113 (B), 52 (A1), 9 (A1n)
  SNV rows, as invariant 1 allows when the row set's p-values change. Not explained yet; back to the operator.
- 2026-11-26 11:39: patients (pat334, 471 tasks per option, tumour and matched normal; the patient oracle; sums over
  roles and statuses, from `out/pat334_<label>/oracle/combined/`; the same 268 keys as develop's). Rules / judge:

  | Measure | develop | B | A1 as built | A1 narrowed |
  |:--|--:|--:|--:|--:|
  | IMPACT: del+1 partners, false ALT reads | 182 / 758 | 154 / 758 | 148 / 132 | 148 / 132 |
  | IMPACT: base partners, false ALT reads | 3,077 / 3,106 | 3,075 / 3,106 | 3,075 / 3,104 | 3,075 / 3,104 |
  | IMPACT: true calls, oracle-ALT reads missed (of 148,101) | 10,125 / 1,459 | 8,844 / 1,459 | 11,516 / 3,558 | 11,513 / 3,558 |
  | IMPACT: true calls, "either" reads credited | 1,156 / 2,598 | 1,174 / 2,598 | 1,134 / 1,214 | 1,134 / 1,214 |
  | ACCESS: del+1 partners, false ALT reads | 64 / 583 | 104 / 583 | 49 / 135 | 49 / 135 |
  | ACCESS: base partners, false ALT reads | 3,169 / 3,501 | 3,164 / 3,501 | 3,163 / 3,455 | 3,163 / 3,456 |
  | ACCESS: true calls, oracle-ALT reads missed (of 86,017) | 4,281 / 1,045 | 3,466 / 1,045 | 4,905 / 2,831 | 4,905 / 2,831 |
  | ACCESS: true calls, "either" reads credited | 1,065 / 1,843 | 1,212 / 1,843 | 1,018 / 1,141 | 1,018 / 1,141 |

  B's judge equals develop's. On patients the narrowing changes 4 reads in all (12 of 268 table rows): the base
  partners that HG002 DNA gave back (272 reads) are not in these rows. The oracle labels a read ALT by the call, the
  base partner and the del+1 partner only, so a read that ends inside the run can be oracle-ALT and still fit
  another run length; the HG002 trace (2026-11-25 23:36) found most of A1's extra misses of that kind.
- 2026-11-26 12:36: the SNV trace (the operator: "Yes, trace them"; job 14261698, `kit/trace334.sbatch`; public HG002
  RNA; 525 rows, every row within 500 bases of the 92 changed SNV rows; `$SP/trace334/*.log`). **Explained, inside the
  class by cause:**
  1. The subset runs give the full-chunk counts at all 92 SNV rows in every build, so the trace shows the real moves.
  2. The SNV's own call never changes. Every moved read (B 742; A1 and A1n 24 each) is one the multi-allelic REF
     guard (`sibling_claims_ref`) gives to a co-annotated delins row whose change lies where the SNV's REF is read.
     All 41 such rows are set `cis` (HG002's own SNV plus a run-length indel on one haplotype, written as one
     delins), in run category "grown". Only RD and antisense depth move at the SNV rows; AD never moves.
  3. B: the delins row's call goes from depth only (exact-carrier, uninformative) to ALT for 670 of these reads (B's
     "either" credit), so the guard takes them from the SNV's REF. A1 and A1n: 24 reads go from ALT to depth only at
     3 delins rows, so the SNV gets them back as REF (one row with counts, 2:105893996 C>T, RD 139 to 142).
  4. Truth (score_hg333's rows.tsv): the 92 changed SNV rows are 46 `wrong` and 46 `var`; 66 change RD (33 of each),
     the other 26 antisense depth only. AD never moves, so FN and FP do not change. At the 33 truth-ALT rows whose
     RD changes (all with a known zygosity), mean |VAF − expected|: het develop
     0.3962, B 0.3867 (13 rows closer, 1 farther), A1 and A1n 0.3963 (1 farther); hom develop 0.6958, B 0.6738
     (5 closer), A1 and A1n unchanged.
  5. The 4 "far" rows of 11:25 were an error in `rna_snvnear.py`: it measured distance to rows whose MAF counts
     change. Their siblings are 1 and 6 bases away (11:117215713 GTTT>GTA, 10:93702522 ACCGCCGCCG>ACCA); these
     siblings' own counts do not change, because the read is antisense or another sibling's ALT guard takes it.
  The trace does not tell A1 from A1n: both move the same 24 reads. Seen in passing, not an option effect: the
  guard checks the sibling alone, so 42 reads in B are ALT for the guard and demoted at the delins row itself
  (`sibling_claimed`); develop has the same asymmetry. Back to the operator for A1's form.
- 2026-11-26 14:25: the operator: "Ok lets go with A1 narrowed, but i think we should record this somehow so we dont
  need to do all these work again". A1's form is A1 narrowed (§3, A1 scope item 6). Recorded so it is not measured
  again: the register's Open list (`docs/reference/read-judgment.md`, this class), the memory note
  `.agents/memory/run-length-reads.md`, and the REF-guard effect as a known effect in
  `docs/harness/measurement-harness.md` ("Known effects"), and a no-run check that sorts each changed no-run row into
  qval-only, ref-guard or unexplained (`d334/bin/norun334.py`), so an SNV row that moves only through the REF guard
  is not a stop-rule item again. Checked: on HG002 RNA its ref-guard rows are the 92 traced rows exactly (B 90, A1 6,
  A1n 6; unexplained 0); on HG002 DNA's two sets, A1n against develop, 0 unexplained in both paths. The #334 tools
  and the earlier arm patches moved from the session scratchpad to `d334/bin/` and `d334/patches/`. The SNV and MNV arms are rebuilt on A1n
  (Sonnet, labels snvn and mnvn, new worktrees `334-snvn` and `334-mnvn`), then measured on HG002 DNA here and on
  HPC (pat334, HG002 RNA, FORTE) as the other options were.
- 2026-11-26 14:45: the MNV arm on A1 narrowed (Sonnet; label mnvn, worktree `334-mnvn`, `.so` 0769d6af, its own).
  The old arm was built on A1's 16:20 snapshot (its judge files equal that snapshot byte for byte); its own changes
  were merged onto A1n per file (`git merge-file`). The six conflicts in `carrier.rs` were all the run-next rule: A1n's
  narrowed rule kept, the arm's older copy dropped. One edit by hand: A1n's rule reads the allele the arm's gate names
  (`on_alt`, which is `result.is_alt` for every read the gate does not judge). A1n's judge files come in whole, so the
  18:31 defect is gone. Gates: `cargo test` 578 pass, clippy, ruff, black clean; pytest 4 expected failures (the
  delins test shared with A1, the 3 kept-base read-end tests the arm amends). A fifth failure was the arm's own new
  test (`test_mnv_run_window_contract.py`, the guard-masked telling base): it expected the judge to count 6 longer-run
  reads ALT, the 18:31 defect written down; corrected to (12, 27) in both paths, as A1n's own judge test of the same
  case (`test_run_window_judge.py`); not a develop test. HG002 against a1n: only MNV rows a run overlaps or touches
  change (wrong-allele set: rules 20, AD down on 5; judge 21, AD down on 7; delins set 0), as the old arm. The m334
  report (rules / judge): del+1 partners false ALT reads a1n 826 / 706, mnvn 811 / 664; del+1 rows ALT 2+ 105 / 75 to
  103 / 70; base partners, true-call misses and gdelins VAF unchanged; 0 count-relation failures. Staged as o334mnvn
  (tarball 65666369; its copy of the test file holds the old expectation, which no count reads). HPC build 14290659.
- 2026-11-26 14:46: the SNV arm on A1 narrowed (Sonnet; label snvn, worktree `334-snvn`, `.so` 121662dd, its own).
  The old arm was built on A1's shared part of 14:56 (`a1_shared_v4`, rules path only; blob ids equal in all four
  files); merged onto A1n per file. One conflict, in `event_for_windows`: A1n's `substituted`/`grows` test first, then
  the arm's SNV branch, then A1n's condition, so SNVs follow the arm, MNV and complex rows A1n, and padded
  one-substitution rows get no window as in A1n. A1n's run-next rule now also applies at the grown SNV windows. Gates:
  `cargo test` 578 pass, clippy, ruff, black clean; pytest 3 failures, all known: the delins test shared with A1, "SNVs
  have no window" (the arm's amendment) and the #409 strict xfail that passes by accident (an SNV in a run, as noted
  for the old arm on 2026-11-25). HG002 DNA: the wrong-allele and delins sets equal a1n in every field (they hold no
  SNV), so the m334 report rows equal a1n's. On the old arm's HG002 SNV set (423 rows), rules path: 347 rows change
  against a1n, all with a run holding the SNV's base (AD down on 309, up on 0; in-class AD 10,268 to 9,321, -9.2%; RD
  4,151 to 3,782, -8.9%); 0 SNVs with no run change; the judge equals a1n's. Against the old arm 199 rows differ (AD up
  on 88, down on 48): A1n's later fixes and its run-next rule at the SNV windows. Staged as o334snvn (tarball
  caa86c3b). HPC build 14291156.
- 2026-11-26 15:08: HG002 RNA, the two arms on A1 narrowed (HPC 14291416 mnvn and 14291441 snvn, 60 tasks COMPLETED
  0:0; rules path; scored against develop, 523,342 rows, `d334/score334.log`). FN, FP1, FP2, ALT reads at truth-REF
  rows and at truth-ALT rows, each against develop: B -5, +4, +1, +7, +1,089; A1 +46, -31, -23, -412, -2,780; A1n
  +18, -9, -4, -212, -1,723; SNVn +86, -321, -199, -4,858, -328,461; MNVn +30, -9, -4, -212, -7,677. SNVn moves only
  SNV rows past A1n: FN 810 to 878 (+68), FP1 -312, FP2 -195. MNVn moves only MNP rows past A1n: FN 11 to 23 (+12),
  ALT reads -5,951; the set has no truth-REF MNP row, so its FP cannot fall. No-run check
  (`d334/bin/norun334_rna_check2.log`, `norun334_rna_snvarm.log`): 0 unexplained rows in every arm; with `--snv-arm`
  SNVn changes 103,922 of 415,962 snv-run rows, and its 63 changed SNV rows with no run are q-value only. Speed (CPU,
  `d334/rna_times334.log`): MNVn 1.09x develop (0.98x A1n); SNVn 6,489 s, 4.67x develop (4.21x A1n), worst chunk c10
  8.56x A1n, a speed-floor item (not timed against the C++ tool); peak RSS 2.56 to 2.62 GB in every arm. The scorer's
  `vaf_med` is ALT/DP, so it falls when a read becomes depth only (SNV rows 0.610 to 0.583; MNP `dvaf_med` -0.027 to
  -0.071) whether or not the REF-to-ALT ratio moves; measure 4 uses the decided VAF, AD/(RD+AD)
  (`d334/bin/rna_vaf334.py`, log beside it; truth rows with DP 10+ in develop). Het rows beside a run (26,315), mean
  |VAF - 0.5|: develop 0.1613, B 0.1613, A1 0.1616, A1n 0.1614, SNVn 0.1630, MNVn 0.1615. Hom rows beside a run
  (15,914), mean |VAF - 1|: 0.0324, 0.0324, 0.0320, 0.0321, 0.0308, 0.0321. At het SNVs a run holds (20,920) SNVn
  takes RD down 7.8% and AD down 5.7% (pooled VAF 0.458 to 0.463), and mean |VAF - 0.5| goes from 0.1485 to 0.1505;
  at hom ones (13,156) from 0.0104 to 0.0088. No option moves a truth row that is not beside a run.
- 2026-11-26 16:05: the patient and FORTE batch for both arms on A1 narrowed (the operator: "Send it and run for
  both"; 16 jobs, all COMPLETED 0:0, no task log with an error; `d334/pat334_arms.log`, `d334/forte334_arms.log`,
  aggregates only). The record so far is committed on `docs/335-source-fixes` (f5b7c260, d590bd89; gate passed).
  Patients (pat334): the sets hold DELINS and MNV rows only, so the SNV arm equals A1n in every cell, and the patients
  cannot measure it. The MNV arm against A1n changes MNV calls only. Oracle-ALT reads credited ALT (rules / judge):
  IMPACT tumour somatic -3,335 / -8,778 (of 113,083 / 120,819), ACCESS tumour somatic -1,707 / -3,674 (of 58,535 /
  60,442), germline -66 to -178. "Either" reads credited ALT: -220 / -291 and -39 / -123. Oracle-REF reads credited
  ALT: 4 to 0 (IMPACT tumour somatic). Partner false ALT: at most 14 fewer (ACCESS tumour base, rules -16 against
  A1n's -2). FORTE: MNVn equals A1n in every stratum (both aggregate tables byte-identical). SNVn against develop
  (148 strata differ from A1n): truth-REF rows with ALT 1+ at DP 10+ 20,314 to 18,143 (-2,171), ALT 2+ 9,012 to
  7,897; het rows with ALT 1+ 98,989 to 97,943 (-1,046); ALT reads at hets -4.1%; wrong-allele rows with ALT 1+
  7,312 to 6,750 (A1n 7,288); no count-relation failure. FORTE CPU: develop 7,336 s, A1n 7,888 (1.08x), MNVn 8,160
  (1.11x), SNVn 26,598 (3.63x). All four options (B, A1n, SNVn, MNVn) are now measured on every data type the plan
  names; the operator chooses.
- 2026-11-26 16:47: the operator: "A1n". A1 narrowed is the rule for this class; B and the two arms are not taken.
  Before the register entry, the one existing test A1n changes (the 4 Rust geometry tests were approved on
  2026-11-25, "Approve all 4"): `tests/test_haplotype_judge_contract.py::test_reads_ending_inside_a_delins_count_
  alike_on_either_allele`. It asserts that the judge counts the 10 REF and 10 ALT reads ending 3 bases into a 24>6
  delins by the bases they hold: (rd, ad) = (20, 20). Under A1n: (10, 10), those 20 reads depth only. The test's
  "unique sequence" holds a GG doublet at the reads' end, a run by the decided definition. But the same case with a
  run-free stretch (`d334/delins_probe/probe.py`, built from a square-free word) gives develop rules (10, 10),
  develop judge (20, 20), A1n rules (10, 10), A1n judge (10, 10). So the change is not the class: it is A1n's judge
  holding the rules path's window at every site (clarification 2), the open choice of 2026-11-25 15:01 ("every
  site" or "only rows with a run"). On real data the two differ little: HG002, 0 of 9 rows with no run change in
  either path (13 reads at no-run sites in the review of 2026-11-25 16:10). Asked of the operator.
- 2026-11-26 18:42: the operator: "Every site" (the question named the test change to (10, 10)). The judge holds
  the rules path's windows at every complex site, also where no run lies, and the test's expectation changes with
  the code. Recorded as RJ-36 in `docs/reference/read-judgment.md` (rule, the options not taken, and an evidence
  paragraph with the four data types); the register's Open bullet for this class is replaced by the class that
  stays open, RJ-23's guard credit for a read that carries another allele beside the event (18:11). Next: land
  A1n's code on a feature branch from develop, with the test change and an outside review measured before any PR.
- 2026-11-26 22:58: landing (the operator: "Yes, land A1n"). Branch `feature/334-run-length-reads` from develop
  d2cf05be, worktree `334-land`; A1n's 10 files applied from the A1n worktree, whose 9 code and test files equal the
  measured patch `o334a1n.patch` byte for byte. The 20 ticket labels in its comments became the rule's ID, RJ-36
  (comments only). Gate: every rc 0, 3393 passed.
- 2026-11-26 23:32: the DNA speed check (the operator: "Go ahead with the DNA speed batch"; HPC pf77, jobs 14380887,
  14380899, gather 14380972, all COMPLETED 0:0; `kit/local/make_pf77.py`, `agg_pf77.py`; `hpc/out/pf77_agg.md`).
  builds/o334a1n against builds/dv6ff (develop's engine) in the same task, pf73's 8 cells (IMPACT and ACCESS, 1 BAM
  x 1,000 / 5,000 / 20,000 rows and a 9- or 10-BAM fill-out), both paths, 3 repeats: median CPU ratio rules 0.956 to
  1.017, judge 0.994 to 1.008; peak memory 0.865 to 1.087; no cell above 1.03 CPU. Against the C++ tool's pf73
  times (other nodes): the rules path takes 0.18 to 0.28 of its wall time; the judge, as on develop, 0.54 at 1,000
  rows and 1.03 to 3.92 from 5,000 rows up. With RNA (FORTE 1.08x, HG002 RNA about 1.1x) A1n is timed on every data
  type it reaches.
- 2026-11-26 23:40: the outside review (Opus, read only) gave 8 findings; two Opus agents measured each on synthetic
  BAMs under develop's and A1n's engines, both paths (`d334/review_probes/SUMMARY.md`, probes and logs in `a/` and
  `b/`). Confirmed gaps where A1n does not yet do what RJ-36 says, none a regression from develop: (1) the judge
  leaves a read's low-quality end bases out of its alignment, so it misses a masked base past the run ((8, 16)
  against (8, 10)); (2) the run-next rule reads masked bytes, so Q is always the next base and a doublet flank lets
  longer-run reads count ALT ((12, 33) against (12, 27), both paths); (4) a run on the ALT alone gets no run-next
  rule (the same counts); a background change at the run's last base switches the rule off in the rules path only
  ((18, 33) against (18, 27)); (5) the judge's Other call short of a window is partial evidence, and the rules path
  gives partial evidence through its nearby-evidence route for reads short of the window with an indel in their
  CIGAR; N counts as a run base; RJ-36 is off where the contig ends one base past the run. Finding 3 (the guard's
  indel tally on the grown span) moves no count. Two needed a decision: (6) a read of the longer allele that ends
  inside the length difference holds the shorter allele's window and is credited (named as a limit at 12:16 item 4
  under the A1 scope of 2026-11-25); (7) at an MNV beside a run, the plain block's bases written with an indel at
  the block are depth only in the rules path and ALT in the judge.
- 2026-11-27 00:00: the operator: "Fix all 7, re-measure all", (6) "Close it in code" (each allele holds its own
  window to its own base past the run), (7) "By bases: ALT in both" (a read whose bases are the plain block counts
  as RJ-4's plain read, whatever its CIGAR; invariant 7). The fix round (Opus, in `334-land`; the state before it is
  `d334/patches/a1n_before_fixround.patch`, sha256 d80d9bfb) adds a test per fix and changes no develop test; then
  the gate, an outside review of the fix, and the fixed build measured again on every data type (HG002 DNA here;
  pat334, HG002 RNA and FORTE on HPC) before the register's evidence is updated.
- 2026-11-27 01:27: fix rounds 1 and 2 (Opus, in `334-land`). Round 1 applied (6) to every read of the longer
  allele, and 5 develop tests failed; round 2 limits it to a run that starts inside the bases both windows hold, and
  no develop test fails. Gate: every exit code 0 (`gate/gate334land_fix2.out`). Frozen as A1f
  (`d334/patches/a1f.patch`, sha256 23f9d72e; HPC builds/o334a1f, job 14455497).
- 2026-11-27 16:22: A1f measured on every data type (A1n, then A1f). HG002 DNA: del+1 false ALT, rules 826 to 815,
  sequence 706 to 706; missed oracle-ALT 1,835 / 1,788 to 1,839 / 1,792; rows with no run, 0 changed. HG002 RNA
  (hg333arms 14456335): FN +18 to +12, FP1 -9 to -10, FP2 -4 to -4. Patients (pat334, rules R_miss): IMPACT tumour
  somatic +1,212 to +51, ACCESS tumour somatic +622 to +451, IMPACT tumour germline +100 to +90; the judge equals A1n.
  FORTE (g333agg 14456505): het unchanged, bad count relations 0. Speed (pf78: 14799933, 14800006, gather 14800032,
  builds/o334a1f against builds/dv6ff in the same task): rules CPU 0.972 to 1.053, two cells above 1.03 (IMPACT and
  ACCESS, 20,000 rows x 1 BAM: 1.053 and 1.049; A1n 1.004 and 1.017); judge 0.979 to 1.007; peak memory 0.944 to
  1.094.
- 2026-11-27 11:50: review c (Opus, read only, probes on synthetic BAMs under both engines and both paths;
  `d334/review_probes/c/SUMMARY.md`). Gaps where A1f does not yet do what RJ-36 and the decisions of 00:00 say: (2) a
  guard mask on the run's last bases switches off (6)'s hold, both paths; (5) the judge has no rule window at an MNV,
  so partial_alt differs between the paths; (6) an MNV read that starts inside the left flank with an indel at the
  block is depth only in the rules path. Speed: the windows depend only on the variant but are built for every read.
  Nits: comments that say "develop" for the reference behaviour; a Rust test before `use super::*;`.
- 2026-11-27 to 2026-11-28 13:35: the operator decided the review's open points. (10) "Fix the text": the judge holds
  the rules path's windows at every site that has one, pure indels (RJ-27's windows) included. (3) "Named limit": a
  longer-allele read that ends in a run starting past the shared core still counts, because its bases tell the alleles
  apart by the core. (D) the judge's DP now equals the rules path's: accepted. A guard hook against `find` from the
  harness root: "Not now". (7) "ALT in both": an MNV read whose bases are the plain block's counts ALT in both paths,
  whatever its run length beside the block and wherever its CIGAR puts the gap (RJ-4's plain read; invariant 7).
  Next: fix round 3 (Opus, in `334-land`; the state before it is `d334/patches/a1f_fix2.patch`), its gate, the review
  probes again, an outside review, and the re-measure on every data type with a pf79 speed batch.
- 2026-11-28 14:50: fix round 3 (Opus, in `334-land`; after it `d334/patches/a1f_fix3.patch`, sha256 05fa5d19).
  Fixed (2), (5), (6) and (7) as decided, each with a new test; every review-c probe now gives the expected counts in
  both paths. The layout and windows are built once per variant: p_diff (2,400 DNA worlds) and p_rna (1,200) move 0
  rows and give byte-identical output; the synthetic rules-path time against develop falls from 1.00x-1.41x to
  0.78x-1.01x. The comment nits are fixed. One test new in this branch changes, as decided:
  `test_an_mnv_read_with_another_run_length_is_partial_in_both_paths` asserted (12, 15) with partial 6 for 7 or 9 T;
  it is now `..._read_past_the_run_is_alt_in_both_paths` and asserts (12, 21) with partial 0. Gate: every exit code 0
  (`gate/gate334land_fix3.out`; pytest 3,481 passed, 11 xfailed; cargo test 577). Open, from the round's probe
  `d334/fix3/p_mnv5.py` and `p_mnv.py` (c), at GA>CG before 8 T: a CG read with 7 T that ends 1 or 2 bases past its
  run is depth only in both paths, and ALT from 3 bases on (develop's rules path: ALT for all); a GA read with 7 or 9
  T read past the run is depth only in the rules path and REF in the judge (develop: partial 6 and REF); a CG read
  with 7 T whose base past the run is at Q2 is ALT in the rules path and depth only in the judge.
- 2026-11-28 15:15: the operator: "Go with recommendations". At an MNV beside a run, a read that holds the whole block
  counts by the block's bases alone (RJ-4's plain read): the ALT block ALT, the REF block REF, whatever its run
  length, however far it reads past the block, and whatever its CIGAR. A listed row that spells the read's run length
  still takes it; RJ-36's growth stays for delins. Next: fix round 4 (Opus, in `334-land`; before it
  `d334/patches/a1f_fix3.patch`); round 3 frozen as builds/o334a1g and measured on every data type while round 4 is
  built, then round 4 measured the same way.
- 2026-11-28 15:55: round 3 (builds/o334a1g, job 15354830; extension 7fd83923) measured on HPC (batch of 15:20, every
  task COMPLETED 0:0). Patients: the whole change from A1f is at MNV rows in the rules path. Oracle-ALT reads counted
  ALT: IMPACT tumour somatic MNV 114,244 to 115,886 (develop 114,251), ACCESS 58,706 to 58,955 (develop 58,706); REF
  and sibling reads counted ALT do not move; the judge and the delins rows do not move. At del+1 partners of germline
  calls the rules path's false ALT reads rise by 8 (IMPACT tumour) and 3 (IMPACT normal) from A1f, still below
  develop's. HG002 RNA (`d334/score334g.log`): FN, FP1, FP2 and ALT on truth-REF rows equal A1f's; ALT reads on
  truth-ALT rows +169. FORTE: equal to A1f in every stratum. Speed (pf79: 15355446, 15355489, gather 15355543):
  rules CPU 0.924 to 1.054, the two 20,000-row cells now 0.924 and 0.969, one cell above 1.03 (IMPACT 5,000 rows x 1
  BAM: 1.054, repeats 1.046 to 1.075; A1f 1.024, A1n 0.956); judge 0.999 to 1.022; peak memory 0.940 to 1.062.
- 2026-11-28 16:22: fix round 4 (Opus; `d334/patches/a1f_fix4.patch`, sha256 f0ff823c) stopped at the gate: two
  develop tests fail, and no expectation changed. `test_an_mnp_read_with_an_insertion_written_after_the_block[6-...]`
  (GC>TA, no run; 6 reads with a 24 bp flank duplicate after the block, another allele by RJ-7): (20, 6, 6) became
  (26, 6, 0). `test_a_pure_insertion_anchored_on_the_last_base_of_a_padded_snv_does_not_route_it` (the sibling's TT
  reads), rules: (10, 10, 0) became (20, 10, 0). Cause: the new MNV rule took every read with an indel at the block,
  not only a change of the run's length. Fix (round 4b, in scope of the decision of 15:15, no new decision): the
  rule takes a read only when each gap in the windows' span is whole copies of the unit of the run beside the block;
  every other read keeps develop's judgment.
- 2026-11-28 17:43: fix round 4b (Opus; `d334/patches/a1f_fix4b.patch`, sha256 cb8e73bd). Gate: every exit code 0
  (`gate/gate334land_fix4b.out`; pytest 3,519 passed, 11 xfailed); both develop tests of 16:22 pass unchanged. Beyond
  the brief, the check_mnp route also judges an MNV read whose gap lies off the block by its own bases (an aligned ALT
  keeps its call; an aligned REF changes only to ALT). Synthetic sweeps: SNV, pure-indel and unequal-delins rows move
  0; the 7 rows whose DP fell from round 3 are all at develop's DP (round 3 had counted a read that develop does not).
  Staged as builds/o334a1h (job 15380962; extension 33b3b9dd) and run with the batch of 22:50 and pf80.
- 2026-11-28 22:56: HG002 DNA, measured here (`d334/m334/report.md`; builds a1g = round 3, `.so` e37a5bc3, and
  a1h = round 4b, c539a003; count relations hold on all 12,244 rows). Against A1f, the true rows do not move: the 418
  true calls and the 1,402 true delins rows move 0 in both paths, and the base partners move 0. Only false alleles
  move, all equal-length: at the del+1 partners, round 4b's rules path +363 ALT reads on 24 rows and the judge +1,005
  on 26 rows (round 3: judge +985); on the 3,466 wrong alleles, rules +665 on 37 rows and judge +1,003 on 26. False ALT
  reads at the del+1 partners, develop / A1f / round 3 / round 4b: rules 1,032 / 815 / 821 / 1,178, judge 1,189 / 706 /
  1,721 / 1,742; of them sibling reads, rules 495 / 319 / 323 / 672, judge 291 / 266 / 1,173 / 1,194. Worked example,
  2:120704164: the truth is ATG>ATTT (4 T), the del+1 partner ATGT>ATTT (an MNV, 3 T); 71 reads carry the truth. A1f
  gives the partner (0, 0) with 71 partial; rounds 3 and 4b give it 71 ALT, because the reads show T T at the block
  and a run one T longer. So "ALT in both" (review c, finding 7) and "block bases only" (15:15) count reads of another
  run length ALT for a false MNV row and gain no true read on HG002. This goes back to the operator before any fix.
- 2026-11-28 23:18: round 4b (builds/o334a1h) measured on HPC (batch of 22:50, every task COMPLETED 0:0;
  `d334/cmp_pat334_a1h.log`, `d334/score334h.log`, `d334/cmp_g333agg_a1h.log`, `hpc/out/pf80_agg.md`). Patients, from
  A1f: oracle-ALT reads counted ALT at true calls, rules path, IMPACT tumour somatic +10 and ACCESS tumour +26 (round
  3: +1,642 and +249; round 4b's scope returns those reads to develop's judgment); false ALT reads at del+1 partners,
  rules path, IMPACT tumour germline +15, IMPACT normal +5, IMPACT tumour somatic +1, all still below develop's; the
  judge does not move. HG002 RNA: FN -1, FP1 and FP2 equal, ALT on truth-REF rows equal, ALT reads on truth-ALT rows
  +20 (round 3: +169); the wrong-allele set does not move. FORTE: every aggregate file byte-identical to A1f's. Speed
  (pf80: 15432869, 15432917, gather 15432981): rules CPU 0.916 to 1.067, one cell above 1.03 (IMPACT 1,000 rows x 1
  BAM: 1.067, repeats 1.103, 1.001, 1.078; A1f 1.001, round 3 1.013), round 3's flagged cell now 1.004; peak memory
  ACCESS 1,000 x 1 1.112 (A1f 1.020); judge 0.976 to 1.005.
- 2026-11-28 23:19: the operator: "Another allele". At an MNV beside a run, a read whose gaps change the run's length
  (whole copies of the run's unit) is another allele in both paths, as RJ-36 (1) and RJ-9 say for a read that reaches
  past the run with another length: neither REF nor ALT, whatever its CIGAR. This replaces "ALT in both" (review c,
  finding 7) and "block bases only" (15:15) for such reads. A read whose bases spell the ALT or REF haplotype exactly
  still counts by its bases, whatever its CIGAR; plain reads (no indel) keep RJ-4's block rule; a listed row that
  spells the read's run length still takes it. Next: fix round 5 (Opus, in `334-land`; before it
  `d334/patches/a1f_fix4b.patch`), its gate and HG002 DNA here, then the re-measure on every data type with pf81.
- 2026-11-29 00:32: fix round 5 (Opus; `d334/patches/a1f_fix5.patch`, sha256 f39d65cb; `.so` 816e2415) stopped at the
  gate on one develop test, as the brief says; no expectation changed. Gate (`gate/gate334land_fix5.out`): every step
  0 but pytest 1 (3,522 passed, 1 failed, 11 xfailed). The test:
  `test_ref_reach_contract.py::test_an_mnv_row_beside_a_listed_length_changing_allele_stays_on_the_rules_path[mnv +
  deletion]`, `MNV_DELETION_ON_DEVELOP = (10, 18, 0)`. Its world: X, the MNV CC>AA before GGGGC; S, a listed delins
  CCGGGGC>AAGGGC (X with one G fewer); 6 S reads, gap past the block, read past the run. Develop counts those 6 reads ALT
  for X and for S; round 5 counts them another allele at X, (10, 12, 6), in both paths, and S keeps them (10, 6, 12).
  Branch tests changed as decided (9, old against new in the agent's report) and 2 new tests of the worked example's
  shape. Not run because of the stop: the sweeps, the speed run, HG002 DNA. Named effect: a true ALT read that starts
  inside a run before the block, written with a gap of one run unit, fits both the ALT and the ALT with the run changed,
  so it is depth only (RJ-36); A1f counted it ALT. Goes to the operator.
- 2026-11-30 10:20: the operator: "we cna change the test", and asked whether these reads should go through phase 3.
  Test changed: `MNV_DELETION_ON_DEVELOP = (10, 18, 0)` is now `MNV_DELETION = (10, 12, 6)`, with its comment and the
  docstring. Phase 3: MNV rows carry no reference context and never reach it (`variant_checks.rs`, "MNPs carry no
  context by design"). It picks the closer of the haplotypes it is given (REF, the ALT, listed siblings), so it cannot
  see an unlisted allele with another run length. For a read past the run it gives the ALT, as round 4b did (+363 rules,
  +1,005 judge false ALT on HG002 DNA). HG002 DNA here (`d334/m334/a1i`, round 5, `.so` 816e2415; `a1j`, a variant
  where an `InRun` read counts by its block bases as a plain read, `d334/src_a1j`, `.so` 905e6da4): round 5 against A1f
  moves no true row in either path; at the del1 partners ALT +5 rules, -13 judge; 2:120704166 GT>TT is A1f's (rules 0, 1,
  70; judge 0, 0, 71). `InRun` reads: 59 at the del1 partners (20 rows), none at true rows (no true MNV row in this
  set). The variant against round 5: del1 ALT +51 rules; the judge, which then uses its own haplotype verdict, +9 ALT
  and +49 partial; gwrong +18 rules, +7 and +50 judge; true rows unmoved. In world K
  (`test_an_mnv_read_whose_gaps_change_a_run_it_ends_inside_is_depth_only`) the variant gives rules (12, 21, 6) and
  judge (12, 15, 12) against round 5's (12, 10, 6): 11 reads with the ALT's exact bases, written with an insertion,
  are depth only in round 5. Not measured: true MNV calls (the patients, ABRA2), where world K's loss would show.
  Gate after the test change (`gate/gate334land_fix5b.out`): every step 0, pytest 3,523 passed, 11 xfailed.
- 2026-11-30 10:59: the operator: "Stage round 5". Build o334a1i (`d334/patches/a1f_fix5b.patch`, sha256 0c7709c0:
  round 5's patch and the test change; extension 91aa15a8) and its batch on HPC: patients, HG002 RNA, FORTE, and pf81
  (develop against o334a1i, pf73's 8 cells, both paths, 3 repeats). Job IDs in the ledger. The bar for the patients:
  oracle-ALT reads counted ALT at true calls not below A1f's, MNV calls above all (the depth-only class).
- 2026-11-30 11:34: the o334a1i batch and pf81 measured (every task COMPLETED; `d334/cmp_class_a1i.log`,
  `d334/score334i.log`, `hpc/out/pf81_agg.md`). Patients, against A1f, oracle-ALT reads counted ALT at true MNV calls:
  judge IMPACT tumour somatic -19, ACCESS tumour somatic -98 (ACCESS XS1 standard BAMs -88, the run beside the change 2
  to 4 bases; `J_miss` +98); rules +5 and +26, as round 4b. Develop and round 4b lose none on the judge. False ALT at
  del+1 partners: rules IMPACT normal germline -2, judge IMPACT tumour somatic -1 (round 4b's +15 and +5 are gone).
  Delins calls unmoved. HG002 RNA: FN, FP1, FP2 and ALT on truth-REF rows equal to A1f's; ALT reads on truth-ALT rows
  -63 (cis rows -61). FORTE: every aggregate file byte-identical to A1f's. Speed (pf81: 15686703, 15686752, gather
  15686768): rules CPU 0.941 to 0.999, judge 0.985 to 1.010, peak memory at most 1.027, no flag. So round 5 removes
  round 4b's false ALT and its speed flags, but the judge path loses 117 true ALT reads at MNV calls where the rules
  path counts them: the paths disagree there. Not yet known: which reads and why (the rules path and the judge call
  the same MNV read rule; the windows each builds may differ: `carrier.rs` drops the MNV reach in cut windows). Goes to
  the operator.
- 2026-11-30 11:55: the operator: "Trace them". A new kit job reads only the oracle tables and traces of o334a1i and
  o334a1f, no BAM (`hpc/kit/pat334_mnvdiag.py` and `.sbatch`, job 15694601; aggregates in
  `hpc/out/pat334_o334a1i/mnvdiag/`). The 11:34 entry is wrong: the paths do not disagree on these reads. 118
  oracle-ALT reads at true MNV calls (ACCESS XS1 standard 88, all but 6 in the b2_4 band) that A1f's judge counted ALT:
  in o334a1i both paths call them not ALT, and A1f's rules path already called them uninformative (the exact-carrier
  rule: an MNP read with an indel at the block). The judge's haplotypes call all 118 Alt (7 of them also Depth or
  Other in a second fit).
  Round 5's MNV override then makes 79 depth only (`InRun`: the read spells the ALT as it is and also the ALT with the
  run changed) and 39 another allele (`OtherRun`: a confident base reads another run length; the oracle has no
  haplotype for an unlisted run length, so it labels them ALT). So this is world K's loss on ABRA2 data, as the 10:20
  entry said it would be. All patient true MNV calls (oracle-ALT reads 186,120): rules ALT 175,592 to 175,623, judge
  184,091 to 183,974; reads of every other label move by 6 or fewer. 42 oracle-ALT reads that both builds' rules count
  ALT and neither judge does: an older split, not round 5's. The open choice is the `InRun` read (79 here): depth only
  (round 5: both paths alike, but the CIGAR decides between two reads with the same bases) or by its block bases as a
  plain read (a1j: the same bases give the same call; HG002 DNA del1 partners +51 rules, +9 judge ALT; patients not
  measured). Goes to the operator.
- 2026-11-30 14:15: the operator: "Stage a1j, measure". a1j is round 5 plus one line in `carrier.rs`: an `InRun` read
  counts by its block bases, as a plain read (`d334/patches/a1j_fix5b.patch` c496d7b7; build o334a1j, extension
  98d3e2b0; jobs 15711542 and 15712432 to 15712717; `d334/cmp_class_a1j.log`, `d334/score334j.log`,
  `hpc/out/pf82_agg.md`). Against round 5:
  - Patients, true MNV calls: oracle-ALT reads counted ALT +79 rules (IMPACT +17, ACCESS +62), +78 judge; no read of
    another label gains ALT there. False partners: del+1 +7 rules and +1 judge (oracle label either), base +1 in both
    paths (label ALT).
  - HG002 DNA (local, `d334/m334`): call and base sets unmoved. Del+1 partners: rules 820 to 871 false ALT reads (32
    of them labelled SIB: BWA scores them 5 to 8 points better on the true allele, the oracle's DP 1 point better on
    the partner's ALT), rows with ALT 2+ 106 to 110; judge 693 to 702 (its haplotypes call 33 of the SIB reads
    partial), rows 74 to 75.
  - HG002 RNA (rules path): FN, FP1, FP2 and ALT reads on truth-REF rows equal; ALT reads on truth-ALT MNP rows +36
    (round 5 lost 63 there against A1f).
  - FORTE: every aggregate file byte-identical but `times.tsv`.
  - Speed (pf82): CPU ratio 0.906 to 1.006, no CPU flag. Peak memory, ACCESS 5,000 x 9, judge: 1.140 against develop
    (per repeat 1.11, 1.11, 1.14; round 5 0.977 on the same cell). No cause in the code: both builds run the haplotype
    fit on every read, and a1j only drops the override for `InRun` reads.
  - Tests (the branch's suite against the a1j build): 10 counting tests change, all in `test_run_window_judge.py`:
    world K (ALT 10 to 21 rules; 10 to 15 ALT and 6 to 12 partial judge) and the 8 cases of the off-block world
    (ALT 10 to 15 in each). In both worlds the reads that change come from another run length by construction.
  So the evidence is mixed. For a1j: truth-ALT MNP rows of HG002 RNA gain 36 ALT reads with no false ALT. Against it:
  the worlds and the HG002 DNA del+1 partners, where the new ALT reads come from another allele. On patients the
  oracle cannot judge these reads: it has no haplotype for an unlisted run length, so a read whose bases fit the ALT
  and the ALT with another run length alike is labelled ALT (the 11:55 entry's "spells the ALT exactly" leaves this
  out). Not yet known: whether bases past what `mnv_block_read` reads (the run and `FLANK` bases past it) tell the 32
  HG002 SIB reads from the partner's ALT; if they do, reading them would keep a1j's gains without its false ALT.
  Goes to the operator.
- 2026-11-30 14:16: the operator: "Trace the 32 reads". Local, public HG002 (`d334/m334/a1i` and `a1j` traces and
  per-read tables; the slice BAM by `samtools view`; scripts in the session scratchpad `trace32bin/`). At every
  checked row the partner is the true allele with its run one unit shorter or longer, and the true allele is the
  read's: 23 of the 32 reads, at 9 of the 14 rows, read by eye, all show it. Round 5 calls each one `InRun` ("told by
  none of its bases", depth only), but each holds a confident base past the run that tells the run's length: the
  check is short. `mnv_block_read` reads the run and only `FLANK` (2) bases past it, and those two tell nothing here:
  - masked by the guard: 5:160043108 ACT>ATT (15 reads; true allele AC>ATT, A + 10 T, partner A + 9 T, then AAA): the
    guard masks the run's first base past it, 160043118 ("1 recurring changes beside the event masked"), and the next
    base is A on both alleles (the AAA shifted by one). The read's bases tell at the run's end + AAA + T, from 7 to
    106 bases into the reads (CIGARs 113M1I12M to 17M1I108M);
  - below the base-quality floor (20): 4:115748914 ATTTAT>ATTTTT (the last T and the first A past the run Q14, Q15;
    the AAC past it tells at Q27 and Q37), 14:93953904, 9:130486384, 16:75498252, 19:36496121, 4:114117472,
    4:46263862, 9:8347090: the bases past the run end in a low-quality tail, and the first confident base where the
    two alleles differ is 3 to 5 bases out.
  So the `InRun` class holds reads that are `OtherRun` by their own bases: under round 5 they are depth only (no harm
  to ALT, but the decided "another allele" is lost); under a1j they count ALT at the wrong row (the 32 false ALT). The
  14 reads labelled either are not yet read. The class fix: read past each run to the first base where the allele as
  it is and the allele with the run changed differ and the read holds a confident base there that no mask covers
  (as `RunNext` already tells a masked run edge for the windows), not a fixed `FLANK`; `InRun` is then a read with no
  such base before its end. Count-affecting (reads move from depth only to another allele); not built, not
  measured. Goes to the operator.
- 2026-11-30 14:40: the operator: "Build fix, measure". Built in the worktree (`carrier.rs`, `mnv_block_read`): where
  a read's bases near the run fit an allele as it is and an allele with the run changed, a new step (`tell`) reads
  on from the block, base by base, to the first base where the two differ, neither masked there, and the read holds a
  confident base that fits one alone: the changed run gives `OtherRun`, the allele as it is gives `Block` (counts by
  the block's bases), no such base before the read's or the prepared bases' end (or both answers on two readings)
  gives `InRun`. Two builds against d2cf05be: a1k (`d334/patches/a1k_fix5b.patch` 680ee362; o334a1k, extension
  6c5f6d92) and a1l, a1k with `InRun` counted by its block bases as in a1j (`a1l_fix5b.patch` 54299612; o334a1l,
  843c8c89). Local: clippy clean, cargo test 577 pass, the 6 counting test files pass on a1k (290), unchanged. New
  test, two worlds (run after and before the block; 16 cases): reads of another run length whose bases from the run's
  end to 2 past the ALT's run are below the minimum quality; read on, the first confident base tells them (another
  allele), and a read that ends or starts at those bases is depth only. a1k passes all 16; a1j fails 13, a1l fails
  the 8 untold cases (it counts them ALT). Measuring both: patients, HG002 RNA, FORTE, speed (pf83) on HPC, HG002 DNA
  here.
  Correction to the 14:15 entry: "In both worlds the reads that change come from another run length by construction"
  is wrong. The 10 tests a1j changes hold `ALT_K` reads (true ALT by construction) that end or start inside a run: in
  world K, 6 ALT reads ending 4 C into the run and 5 ALT reads starting at the GC run before the block; in the
  off-block world, those 5. a1l changes the same 10 (its counts equal a1j's there). So the worlds give each side one
  case: reads that no base tells are true ALT there, and another run length in the new test.
- 2026-11-30 16:04: a1k and a1l measured, a defect found and fixed, the fix measured (a1m, a1p).
  - a1k against round 5 (a1i): no ALT change on patients (the oracle's ALT columns), FORTE (every aggregate file the
    same), or HG002 DNA call and base; at the HG002 DNA del+1 partners and gwrong rows, about 40 reads per path move
    from depth only to partial. HG002 RNA: true ALT +0, no false ALT. a1l: as a1j on patients (+79 rules, +78 sequence
    ALT reads at true MNV calls, which the oracle cannot judge; false del+1 partners +7 and +1, base partners +1 and
    +1); HG002 RNA true ALT +8 (a1j
    +36); HG002 DNA del+1 false ALT +18 rules and +7 sequence (a1j +51 and +9). Speed (pf83, dv6ff = 1): CPU 0.91 to
    1.01 in all 16 cells of each; one peak-memory flag (a1k, ACCESS 20,000 x 1 rules, 1.118; a1l 1.040 there).
  - The defect: the scan read on across a splice junction or another insertion or deletion past the run, where the
    read's bases are no longer in step with the reference read on. Fixed in `mnv_block_read` with `in_step_query`:
    each side is read only up to the read's first splice junction, or insertion or deletion outside the bases its gaps
    are taken from. New test (`test_an_mnv_read_is_read_on_only_to_its_next_gap_past_the_run`, both paths): a read of
    another run length with a second deletion past the run; a1k counts its bases past that deletion as the ALT's
    (12, 21, 0), the bound gives (12, 15, 0). Builds: a1m = a1k + the bound (`a1m_fix5b.patch` 31d5edfb; o334a1m,
    extension 7850a975) and a1p = a1l + the bound (`a1p_fix5b.patch` 65746822; o334a1p, 6f0b3355).
  - a1m equals a1k, and a1p equals a1l, on every measured row: patients (`pat334_oracle.tsv` byte for byte), FORTE,
    HG002 RNA, HG002 DNA. The bound changes no measured count; only the new test reaches it. Local: cargo test 577
    pass; full pytest on the a1m worktree build 3541 pass, 11 xfail; ruff and CI black clean. Speed (pf84, dv6ff = 1):
    CPU 0.97 to 1.02 except the 1,000 x 1 rules cells (a1m 1.047 and 1.048, a1p 1.034; their repeats 0.98 to 1.09,
    runs of 10 to 13 s), peak memory 0.84 to 1.04: pf83's memory flag does not come back.
  - Traced on HG002 RNA (`runs/trace334m`, o334a1i against o334a1m, 28 rows): a1k and a1m change 10 RNA rows, 46
    reads from REF to partial, among them SNV rows inside two MNVs that HG002 truth gives hom ALT (19:4961779 AA>TT,
    20:36528445 GA>AC). The SNV rows change through the multi-allelic REF guard (`sibling_claims_ref`): for each REF
    read it judges the MNV again, and its look now reads past the run and finds the block's ALT bases (the guard
    drops a REF call 112 times for AA>TT and 216 for GA>AC; round 5 0 and 54). These reads carry the ALT block by
    their own bases, written a base off, so their aligned base at the SNV reads REF. At a hom ALT site they are not
    REF: REF falls (19:4961780 A>T 35 to 26, 20:36528445 G>A 31 to 24), and ALT fragments rise where the dropped REF
    mate was the fragment's other read (20:36528445 G>A 97 to 102, 20:36528446 A>C 95 to 99). ALT reads do not
    change.
  - Not fixed: the MNV rows themselves still count these reads partial, not ALT (19:4961779 AA>TT 451 ALT, 87
    partial in a1i, a1k and a1m). Their own call never reaches the block judge for these reads, while the guard's
    look, which lays the MNV out without the MNV's own guard, does. Probable cause (not traced): a splice junction or
    a guard mask inside the MNV's own windows. Older than RJ-36: in round 5 the two looks already differ (partial
    against another run length) but agree that the read is not ALT. Goes to the operator.
- 2026-11-30 18:38: the operator: "discuss, no pattern that can help us remove the false positives from a1p?", then
  "Build a1q, measure". a1q = a1m plus the mate rule. A read the bounded scan leaves untold (`InRun`) takes its
  mate's call at the same row, by the read's pair and read number:
  - the mate is another allele (partial): partial;
  - the mate's call is the read's own block call (both ALT, or both REF): that call;
  - the mate is depth only, absent, not over the row, or calls the other allele: depth only, as in a1m.
  "Both REF: REF" extends the earlier table, which said "mate untold, absent, or REF: depth only" for an ALT block.
  The block call is the rules' call on the read's own bases (`mnv_block_call`, with RJ-25's telling base) in both
  paths, so both paths count such a read alike. Code: `InRun(t)` carries the read index; `ClassifyResult.run_untold`
  carries the block call (`RunUntold`); the engine holds each untold read until the row's reads are counted, then
  counts it from its mate's call (DP and the fragment already hold it; the fragment already takes the mate's call).
  An MNV row only; amplicon mode keys R1 and R2 apart, so no read finds its mate there. Logs: `mate_told` in the
  decisions line.
  - Tests: new `test_an_mnv_read_whose_bases_tell_neither_run_length_takes_its_mates_call` (36 cases: 9 mate cases,
    gap at or 2 bases off the block, both paths; on the a1m build the 16 cases the rule changes fail, the 20 others
    pass) and `test_an_untold_mnv_reads_last_read_call_line_is_its_count` (6 cases). No existing test changes. cargo
    test 577 pass; full pytest 3583 pass, 11 xfail; clippy, ruff, CI black clean.
  - Builds: a1q (`a1q_fix5b.patch` c29dc4e1; o334a1q, extension d5727e1b) and a1q2 (`a1q2_fix5b.patch` 53749516;
    o334a1q2, 10da32d5). a1q2 = a1q, and the mate step writes the read's `read call` line again with its final call
    (`rule=mate_call`). The patient oracle keeps each read's last `read call` line; a1q's own line did not parse as
    one, so a1q's patient table equalled a1m's byte for byte. a1q2's counts equal a1q's (HG002 DNA, every row).
  - Against a1m (a1p beside it):

    | Data | a1p | a1q |
    |:--|:--|:--|
    | Patients, ALT reads at true MNV calls the oracle labels ALT (rules, sequence) | +79, +78 | +37, +45 |
    | Patients, ALT reads at false partners (del+1 and base) | +8, +2 | 0, 0 |
    | HG002 DNA, false del+1 rows: ALT reads | +18, +7 | 0, +1 |
    | HG002 DNA, false del+1 rows: partial reads | +0, +11 | +7, +9 |
    | HG002 RNA, true ALT (20:36528445 GA>AC hom ALT) | +8 over 2 MNV rows, SNV REF -1 on 4 rows | +4 on 1 row |
    | FORTE (9 aggregate files) | equal | equal |

    Patients: a1q keeps 4 of a1p's 17 IMPACT and 33 of its 62 ACCESS rules gains (sequence 6 of 16, 39 of 62). The
    oracle cannot prove these true (no haplotype for an unlisted run length, as above); a1q's rest on the mate's own
    call. HG002 DNA: the one sequence-path ALT read (16:113883 GCTGCC>GCCCTG) takes its mate's ALT call, which the
    haplotype judge already made in a1m (the rules path calls that mate depth only); the oracle labels both reads
    `either` (they fit the row's ALT and the true allele alike). Per-read, false del+1 rows, rules path: a1p turns 3
    SIB-labelled reads ALT; a1q turns them partial.
  - Speed (pf85, dv6ff = 1; builds A, m, q in each task): a1q CPU 0.970 to 1.024 in all 16 cells; one peak-memory
    flag, ACCESS 5,000 x 1 judge, a1q 1.153 with a1m 1.164 in the same tasks (a1m 0.84 to 1.04 in pf84).
  - The operator chooses among a1m, a1p and a1q. Then the outside review, the docs, the CHANGELOG and the gate.
- 2026-11-30 21:47: the operator: "Land a1q". The worktree's code and tests equal `a1q2_fix5b.patch` byte for byte
  (its extension built after the last source edit). Next: the outside review (Opus, read only, probes on synthetic BAMs
  under develop's and the worktree's engines, both paths; `d334/review_probes/d/`), RJ-36's text and evidence, the
  CHANGELOG, the gate, then "send it". Develop against the landed build (a1q2; a1q on HG002 RNA and FORTE, whose
  counts equal a1q2's), for the register (rules / judge):
  - Patients (`hpc/out/pat334/` against `pat334_o334a1q2/`, sums over roles, statuses and BAM kinds): false ALT
    reads at del+1 partners IMPACT 182 / 758 to 146 / 131, ACCESS 64 / 583 to 49 / 133; at base partners IMPACT 3,077
    / 3,106 to 3,077 / 3,104, ACCESS 3,169 / 3,501 to 3,163 / 3,455; oracle-ALT reads missed at true calls IMPACT
    10,125 / 1,459 to 10,319 / 3,571 of 148,101, ACCESS 4,281 / 1,045 to 4,675 / 2,890 of 86,017; of them at true MNV
    calls IMPACT 8,214 / 1,457 to 8,212 / 1,470, ACCESS 2,307 / 572 to 2,248 / 631; "either" reads credited at true
    calls IMPACT 1,156 / 2,598 to 1,146 / 1,213, ACCESS 1,065 / 1,843 to 1,018 / 1,141.
  - HG002 DNA (`d334/m334/report.md`): false ALT reads at del+1 partners 1,032 / 1,189 to 820 / 694, at base partners
    726 / 1,483 to 672 / 1,204; oracle-ALT reads missed at true calls 1,402 / 27 to 1,839 / 1,792; "either" credited
    797 / 2,368 to 711 / 733.
  - HG002 RNA (`d334/score334q.log`; the a1q MAFs copied into `d334/rna_tree/*/A1q`): FN 1,510 to 1,522 (INS +8, DEL
    +3, DELINS +1), FP1 -10, FP2 -4, ALT reads on truth-REF rows -270, on truth-ALT rows -1,672 (MNP -54, SNV -2).
  - FORTE: every aggregate file equals A1f's (a1g to a1q in turn): wrong rows, ALT reads at depth 10+ 25,733 to
    25,551, rows with ALT 1+ 7,312 to 7,286; het rows unchanged.
- 2026-11-30 22:09: review d (Opus, read only; probes on synthetic BAMs under develop's engine (venvs/335-docs) and
  the worktree's (venvs/334-land), both paths; `d334/review_probes/d/`, its report in `SUMMARY.md` there). World: the
  tests' MNV world, GA>CG before 8 T; untold reads hold the block and one T more and end 6 T into the run. Counts (RD,
  AD, partial):
  1. Rules path, the MNV row with its component SNVs listed: the sibling guards claim an untold read before the mate
     rule sees it (`engine.rs`: `sibling_claimed` sets `partial` before the `run_untold` branch; `sibling_claims_ref`
     also runs for uninformative reads). With an ALT mate the rules path gives (12, 21, 6), the sequence path the
     decided (12, 27, 0); develop (12, 27, 0) in both. A gap against "both paths alike"; its partial for reads with
     no mate dates from round 5.
  2. Rules path, the component SNV row (G>C): the REF guard claims a read only when the MNV calls it ALT or a grown
     run's masked base left it depth only (`sibling_claims_ref`), not when the MNV calls it another allele (`OtherRun`)
     or untold with an ALT block. So a read written with the block shifted, whose own base at the SNV is C, counts REF
     by its aligned G: told reads (12, 15, 6) on develop to (18, 15, 0); untold reads with ALT mates (12, 21, 6) to
     (18, 21, 0). A regression from develop and invariant 7 (REF by placement). The sequence path does not move.
  3. RNA, per-transcript counts: `count_per_transcript` has no mate rule, so a transcript misses the mate-told reads:
     ALT case row AD 27, T1 21 (develop 27); REF case row RD 24, T1 15 (develop 24). A regression from develop.
  4. RNA with `--enforce-strandedness`: antisense untold reads leave the loop before the mate rule, so
     `antisense_depth` / `antisense_strand_alt_count` are 33 / 21 where the run without enforcement and develop give
     39 / 27.
  5. Smaller: a mate-told pair's fragment takes the mate's strand (ADF forward/reverse and FSB differ from the pair
     counted directly; within "the fragment is unchanged"); not measured, sequence path: `decide.rs` copies the
     haplotype verdict's off-anchor admission onto `InRun`/`OtherRun` reads, and mate-told ALT reads carry no shared
     spelled bits.
  Sound: the four count relations and any_alt = AD + partial on about 400 counts; binning invariance (5 geometries
  and a decoy row); input order and 4 threads (0 differences); a pair written twice, a conflicting second read 2,
  both mates untold; the decided 9 x 2 mate matrix in both paths with no sibling listed; amplicon mode; UMI; every
  read-level field of a mate-told read equals that of a plain read of the same span and mate (strand, distances,
  mFSD, RNA sense and splice); fragments unchanged; promotion to ALT only where the read's own bases call the ALT
  block; speed linear to 48,000 pairs (rules 204 ms against develop's 193 ms, sequence 6.75 s against 6.97 s);
  `_rs.pyi` unchanged. Goes to the operator.
- 2026-12-01 06:44: the operator, on review d: "Ok go with recommendations": fix all four; 3 and 4 as one class
  fix, one final call per read that every output reads; re-measure every data type; a synthetic test for the
  off-anchor admission, fixed only if it shows a wrong count. Build a1r (`a1r_fix5b.patch` 43efafc9, against
  d2cf05be):
  - 1 and 2, the rules path's guards: a `row_call` gives each read its call at a row. The guards weigh an untold read
    as its block's call (REF or ALT; a block with no call stays depth only), and the REF guard also claims a read the
    MNV reads by an ALT block, in its run (`run_untold`) or with another run length (`other_run_block`, new).
  - 3 and 4, one call per read: the main loop stores each untold read's final call (`MateCalls`, keyed by the pair,
    read 1 or 2 and the block call); the per-transcript counts and the junction test (ASJD) read it; an antisense
    read left out by `--enforce-strandedness` takes its mate's call in the antisense tallies and counts nowhere else.
  - Probes, rerun (`review_probes/d/logs_r5/`): 1, rules equals sequence equals the decided table in all 18 cases;
    2, the SNV row equals develop's ((12, 15, 6); with ALT mates (12, 21, 6)); 3, T1 27,12,39 and 15,24,39 (develop's);
    4, 39 / 27 and 39 / 15 with enforcement (develop's); ASJD, spliced untold reads vote as plain reads do, and not
    where the mate calls the other allele. The off-anchor probe: a block inside a trailing insertion is admitted on the
    sequence path and not on the rules path, as on develop (an Open item in the register); no fix.
  - Tests: 5 new in `tests/test_run_window_judge.py` (44 cases); the review's logs on a1q2 show each shape at the
    wrong value. Gate: ruff, black, mypy, clippy, cargo test (577), pytest (3,614 passed, 11 xfailed).
  - HG002 DNA (`d334/m334/a1r`, extension 002d5708): the sequence path equals a1q2 in every data row of all five
    MAFs (the tree's call, base and del1 sets and the gwrong and gdelins row sets); the oracle table equals a1q2's
    byte for byte. The rules path equals a1q2 in the tree and in gdelins; in gwrong 6 of 3,466 false-allele rows
    move, partial only (+1, +2, +5, +1, +8, +2), each a delins row beside a listed MNV whose ALT block the reads carry:
    the REF guard gives those reads to the MNV again, as develop did (e.g. 18:12040283 TC>CAT partial develop 24, a1q2
    15, a1r 23). RD, AD and DP do not move; no count-relation failure in 12,244 rows.
  - HPC batch o334a1r and pf86 (submitted 09:02, all 1,249 tasks COMPLETED by 09:38; ledger 09:44):
    - Patients: `pat334_o334a1r/oracle/combined/pat334_oracle.tsv` equals a1q2's byte for byte (462b2ad6).
    - FORTE: all 10 aggregate files equal a1q's (times.tsv aside).
    - HG002 RNA (`d334/score334r.log`, the MAFs in `d334/rna_tree/*/A1r`): FN, FP1, FP2 and ALT reads equal a1q's
      (FN 1,522; develop 1,510). 32 rows move against a1q, AD never: at the SNV rows inside 8 MNVs RD falls to the MNV
      row's own RD (20:36528445 G>A 24 to 1, the GA>AC row's RD 1; 6:42691795 C>T 6 to 1; 12:121185082 C>A 5 to 1),
      those reads becoming partial; antisense depth falls with them; 20:36528445 GA>AC's transcript counts 103 to 107,
      the row's AD; 19:4961779 AA>TT partial 87 to 86. VAF (`d334/bin/rna_vaf334_a1r.log`): hom rows beside a run
      RD -50, mean |VAF - 1| 0.0321 (as a1q; snv-run 0.0104 to 0.0103); het rows beside a run RD -22, 0.1614 (as a1q).
    - Speed (`hpc/out/pf86_agg.md`; m = a1q2, q = a1r, A = develop): a1r CPU 0.969 to 1.035 in all 16 cells, one
      flag (IMPACT 5,000 x 1 rules 1.035; a1q2 1.046 in the same tasks; repeat 3 on one slower node 1.10 for both); peak
      memory at most 1.066 (a1q2 1.125 at ACCESS 5,000 x 9 judge in the same tasks).
  - Next: RJ-36's evidence and the CHANGELOG hold these numbers; the gate, then "send it".
- 2026-12-01 10:40: PR #447 (commit 3fabd4ee). Greptile (4/5) found one real gap: on the rules path an MNV read
  whose gaps change the run's length (another allele, or depth only) lost the N flag of its block, so it left
  `n_count` and mFSD's N class (the sequence judge sets the flag itself). Fixed: both results keep the block call's
  N flag. Test: `test_an_mnv_read_with_another_run_length_and_an_n_in_its_block_keeps_its_n` (rules `n_count` 0 to 6,
  as the sequence path). RD, AD, DP and partial do not move, so no re-measure.

## 8. Cost log

| Date | Reviews | Conditions (added, removed) | HPC batches (tasks) | Agent tokens |
|:--|--:|:--|:--|--:|
| 2026-11-24 | 0 | 0, 0 | 0 | 156,990 (Fable, the survey) |
| 2026-11-24 | 1 | 0, 0 | 0 | 458,970 (Sonnet, the shared build: 346,426; Opus, its review: 112,544) |
| 2026-11-25 | 1 | 0, 0 | 0 | 140,760 (Sonnet, the narrow rebuild: 25,415; Opus, its review: 115,345) |
| 2026-11-25 | 1 | 0, 0 | 0 | 186,682 (Sonnet, the port: 24,177; Opus, the HG002 trace: 162,505) |
| 2026-11-25 | 0 | 1, 0 (the masked base past a grown run, operator) | 0 | 134,147 (Sonnet, two rounds of fixes: 45,265 and 88,882) |
| 2026-11-25 | 0 | 0, 0 | 0 | 1,497,913 (Sonnet, the four option builds: A1 judge 320,951; A2 judge 434,858; B 416,812; SNV arm 325,292) |
| 2026-11-25 | 1 | 0, 0 | 0 | 116,667 (Opus, the review of A1's judge half) |
| 2026-11-25 | 1 | 0, 0 | 0 | 112,981 (Opus, the review of the SNV arm) |
| 2026-11-25 | 0 | 0, 0 | 0 | 231,870 (Sonnet, the fix round of A1's judge half) |
| 2026-11-25 | 1 | 0, 0 | 0 | 173,336 (Opus, the review of B) |
| 2026-11-25 | 1 | 0, 0 | 0 | 180,110 (Opus, the review of A2's judge half) |
| 2026-11-25 | 0 | 0, 0 | 0 | 381,817 (Sonnet, the fix round of the SNV arm) |
| 2026-11-25 | 0 | 0, 0 | 0 | 419,423 (Sonnet, the MNV arm build) |
| 2026-11-25 | 1 | 0, 0 | 0 | 140,273 (Opus, the review of the MNV arm) |
| 2026-11-25 | 0 | 0, 0 | 0 | 145,078 (Sonnet, the telling-base check of A1) |
| 2026-11-25 | 0 | 0, 0 | 0 | 428,039 (Sonnet, the fix round of B) |
| 2026-11-25 | 0 | 0, 0 | 0 | 345,386 (Sonnet, the fix round and timing of A2) |
| 2026-11-25 | 0 | 0, 0 | 0 | 226,074 (Sonnet, the fix round of A1's telling base) |
| 2026-11-25 | 0 | 0, 0 | 0 | 388,178 (Sonnet, the fix round of the MNV arm) |
| 2026-11-25 | 0 | 0, 0 | 0 | 207,733 (Sonnet, the HG002 DNA measurement of develop, A1 and B) |
| 2026-11-25 | 0 | 0, 0 | 0 | 346,587 (Sonnet, the HPC batch for the options, staged and dry-run) |
| 2026-11-25 | 0 | 0, 0 | 0 | 304,598 (Sonnet, A1 narrowed) |
| 2026-11-25 | 1 | 0, 0 | 0 | 111,955 (Opus, the trace of A1's missed ALT reads) |
| 2026-11-26 | 0 | 0, 0 | 1 (batch 334opt: 3 builds; per option 471 arms, 471 oracle, 1 combine, 30 HG002 RNA, 250 FORTE, 1 aggregate: 3,672 tasks) | 0 |
| 2026-11-26 | 0 | 0, 0 | 1 (trace334: 4 tasks) | 0 |
| 2026-11-26 | 0 | 0, 0 | 0 | 197,252 (Sonnet, the MNV arm on A1 narrowed) |
| 2026-11-26 | 0 | 0, 0 | 0 | 176,819 (Sonnet, the SNV arm on A1 narrowed) |
| 2026-11-26 | 0 | 0, 0 | 1 (pf77: 24 tasks and a gather) | 0 |
| 2026-11-26 | 1 | 0, 0 | 0 | 660,204 (Opus, the review of A1n's diff: 113,687; Opus, its two probe rounds: 239,016 and 307,501) |
| 2026-11-27 | 1 | 0, 0 | 0 | 699,360 (Opus: the two fix rounds and review c, 153,218, 355,567 and 190,575) |
| 2026-11-27 | 0 | 0, 0 | 1 (o334a1f: 1 build; 471 arms, 471 oracle, 1 combine, 30 HG002 RNA, 250 FORTE, 1 aggregate: 1,225 tasks) | 0 |
| 2026-11-27 | 0 | 0, 0 | 1 (pf78: 24 tasks and a gather) | 0 |
| 2026-11-28 | 0 | 0, 0 | 0 | 204,550 (Opus, fix round 3) |
| 2026-11-28 | 0 | 0, 0 | 1 (o334a1g: 1 build; 471 arms, 471 oracle, 1 combine, 30 HG002 RNA, 250 FORTE, 1 aggregate: 1,225 tasks) | 0 |
| 2026-11-28 | 0 | 0, 0 | 1 (pf79: 24 tasks and a gather) | 0 |
| 2026-11-28 | 0 | 0, 0 | 0 | 184,240 (Opus, fix round 4) |
| 2026-11-30 | 0 | 0, 0 | 1 (o334a1q: 1 build; 471 arms, 471 oracle, 1 combine, 30 HG002 RNA, 250 FORTE, 1 aggregate: 1,225 tasks) | 0 |
| 2026-11-30 | 0 | 0, 0 | 1 (pf85: 24 tasks and a gather) | 0 |
| 2026-11-30 | 0 | 0, 0 | 1 (o334a1q2: 1 build; 471 arms, 471 oracle, 1 combine: 944 tasks) | 0 |
| 2026-11-30 | 1 | 0, 0 | 0 | 352,521 (Opus, review d) |
| 2026-12-01 | 0 | 0, 0 | 1 (o334a1r: 1 build; 471 arms, 471 oracle, 1 combine, 30 HG002 RNA, 250 FORTE, 1 aggregate: 1,225 tasks) | 0 |
| 2026-12-01 | 0 | 0, 0 | 1 (pf86: 24 tasks and a gather) | 0 |
