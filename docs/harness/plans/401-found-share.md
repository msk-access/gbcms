# How many reads make an allele that nobody listed (#401, with #306)

Status: measured and decided 2027-01-01: a tie is partial, with no exception for reach (RJ-25; section 7); the share
stays as it is, option A (section 8); the search goes in 6.8.0, before the judge becomes the default (section 9); the
line of 3 fragments and 5% stays sharp, with no note on the rows near it (#306; section 10). The line of 2 fragments in
the error census stays at 2 (#306, decided 2027-01-02; section 10). The search is measured and not built. The
base-by-base search was measured twice: scored by the molecule's copy it fails marks 4, 6 and 8 (section 6, 2026-12-31);
scored by what each read shows, with the witness rule, it passes all marks but speed on HG002 (section 7, 2027-01-01).
Options A to D and the bar were fixed before any number was read; E was added after (section 4).

## 1. The question

An allele that the input does not list, but that the reads spell, is a rival of the row's ALT (RJ-25). A read that fits
both is partial evidence, not ALT. The allele must first pass a test of presence (`carrier::is_found`):

- 3 fragments or more spell it, **and**
- they are 5% or more of the fragments of the allele it is nearest to, by its bases: REF or the ALT.

The share is there to leave out errors: an allele must recur above the errors of the molecules it could come from.
Two things can go wrong:

- **The wrong source (#401).** "Nearest by its bases" can name an allele that has almost no reads. Example (public,
  HG002 chr4:660975, a 289-base insertion on both copies): 3 fragments spell a 4-base insertion. It is 4 bases from REF
  and 285 from the ALT, so it is weighed against the 2 REF fragments. It passes, and 11 true ALT reads turn partial.
- **The cliff (#306).** One fragment more or less can put an allele over the line, and many reads change at once.

## 2. The options: whose fragments the 5% is taken over

| | Rule | Conditions |
|:--|:--|--:|
| A | As today: the allele nearest by its bases | 0 |
| B | Where one change (one substitution, or one insertion or deletion of any length) separates it from REF and one from the ALT, either can be its source: the larger of the two. Else as A | 1 |
| C | Where the nearest allele has fewer fragments than the found one, it cannot be the source of so many errors: the larger of the two. Else as A | 1 |
| D | Always the larger of the two (near the rule before 2026-10-31, left because a site's REF reads hid alleles beside a rare ALT) | 0 |

For the cliff: keep it as it is; name the rows near it; or a middle zone, where the allele keeps the reads that spell it
and holds back no other read.

Not options: a listed allele is always present (invariant 7); no model of error rates; the read-need rules of
REJ-20261114-001 are another test.

## 3. Measurement and bar

One build of develop `42527086` with a measurement switch (`src_d401`, never merged). It writes each presence test with
its counts under every option. A runs on every set; an option runs where one of its decisions differs from A.

1. **Control.** A gives develop's counts in every row.
2. **HG002 reads of known truth** (`c246`, `tr`, `sv`, `sub61`; truth v2dbq20): reads of the ALT that count ALT, reads of
   REF or of another allele that count ALT. A class fails past 0.5 points and 2 reads.
3. **A real third allele keeps its place.** HG002 places with two different ALT alleles: reads of the other allele that
   count ALT must not rise. Made-up reads: a third allele at 50%, 25%, 10%, 5% and 2% of the molecules, beside an ALT
   that is common, rare or on both copies.
4. **Patient sets** (IMPACT, ACCESS, WES): the reads that move, by direction; the matched normals gain no ALT.
5. **The contract tests** under each option.
6. **The cliff:** per data type, the found alleles within one fragment of their bar, and the rows and reads that move
   when the bar moves by one fragment up or down, on both paths (RNA is on the rules path).

Cannot see: a real third allele in a tumour with known molecules (made-up reads stand in); RNA under the judge (#333).

## 4. Results (2026-12-31)

**A fifth option, added after the first numbers.** The contract tests showed where C is wrong (below), and the two wrong
shapes gave a narrower rule: **E**, as A, but where REF is the nearest and has fewer fragments than the found allele, the
ALT's. It was measured on the same sets with the same bar.

**Control.** A equals develop in every column: judge 40,441 rows, rules path 30,797 rows, the structural set in 36 parts
13,472 rows (8 SNV rows of the rules path are counted by the judge there, as develop does).

| | A | B | C | D | E |
|:--|--:|--:|--:|--:|--:|
| HG002 insertions of 50 to 299 bases, true ALT reads that count ALT (of 1,270) | 866 | 876 | 876 | 876 | 876 |
| Reads that change call in every other class, and in `c246` and `tr` | – | 0 | 0 | 0 | 0 |
| Patient rows that move (judge; 25,677 rows of IMPACT, ACCESS, WES) | 0 | 0 | 1 | 6 | 0 |
| Rare ALT (10 reads), a real second allele (16), 1000 REF: ALT reads counted, judge | 10 | 10 | **32** | **32** | 10 |
| REF nearly gone (2), a real second allele near REF (5), 200 ALT: REF reads counted, judge | 2 | 2 | **7** | **7** | **7** |
| Contract tests that fail (668 Rust, 1,443 Python) | 0 | 2 | 1 | 4 | 0 |

- **The whole gain is one row.** All ten reads are in chr4:660975: (RD, AD, partial) (0, 19, 12) becomes (0, 29, 1). Its
  VAF is 1.0 under every option. One other row (chr18:74617096) moves four reads from partial to depth only or out of DP.
- The ticket's 79 ALT reads for that row are 19 today: since RJ-23's change of 2026-11-02 a read inside a long insert
  counts in depth only. The share holds back 10 of the 29 that are left.
- C and D fail bar 3: the reads of the second allele count ALT. B breaks the two tests that hold the decision of
  2026-10-31. E passes the bar, but counts five reads of another allele as REF in the mirror shape, which the bar did not
  ask about.

**The cliff (#306).** The bar moved by one fragment, up and down:

| | Judge: rows that move (VAF by more than 0.01) | Rules path |
|:--|--:|--:|
| IMPACT (21,064 rows) | 6 and 9 (0 and 1) | 8 and 13 (3 and 2) |
| ACCESS (4,259) | 2 and 4 (0 and 0) | 10 and 4 (2 and 0) |
| WES (354) | 0 and 0 | 1 and 1 (1 and 0) |
| RNA, FORTE (94) | not on the judge | 2 and 0 (1 and 0) |
| HG002, seven sets (5,026) | 30 and 46 (17 and 26) | 65 and 21 (57 and 17) |

On the truth sets a higher bar gives 15 true ALT reads in `c246` and takes 16 true REF reads; a lower bar only takes. A
middle zone or a name in the diagnostic can touch only these rows.

**Other tools.** Mutect2 weighs a branch of its graph against all reads at the point where it splits off (bioRxiv 861054).
Strelka2 keeps haplotypes of 3 reads or more and takes the one with the most reads as the true one when it looks for an
error of it (bioRxiv 192872). freebayes, DeepVariant and VarDict take the share over the depth (`435-context-read-test.md`).
These are callers, near option D. None of them must keep a read of a second allele out of a given ALT's count, which is
where D fails here.

## 5. A second allele at depth, every molecule known (2026-12-31)

Public HG002 read pairs with their own lengths, qualities and errors, each written onto REF, the ALT or a second allele one
change away, then aligned with BWA: 80 real events of GRCh38 chr1-3 (ten of each class), 600 molecules at each
(`r3/check331/deep401.py`). Reads the judge calls wrong:

| Molecules REF / ALT / second | Wrong call | A | B | C | D | E |
|:--|:--|--:|--:|--:|--:|--:|
| 582 / 0 / 18, second near the ALT | second counted ALT (of 1,482 reads) | 87 | 180 | 258 | 258 | 87 |
| 584 / 6 / 10, second near the ALT | second counted ALT (820) | 64 | 119 | 138 | 148 | 64 |
| 540 / 30 / 30, second near the ALT | second counted ALT | 137 | 232 | 188 | 320 | 137 |
| 4 / 584 / 12, second near REF | second counted REF (1,063) | 186 | 186 | 229 | 229 | 229 |
| 570 / 30 / 0 and 0 / 600 / 0, no second allele | any row that moves | – | 0 | 0 | 0 | 0 |

- **A is the lowest in every mix.** B, C and D add wrong ALT reads at insertions of 1 to 49 bases, C and D also at delins; E adds
  wrong REF reads at delins. B's harm was not seen before this set.
- The reads A calls wrong are not a matter of the share (next part), so no option lowers them.
- True ALT at 6 molecules in 600: 358 of 360 reads under A, 358 or 359 under the others.
- The older spike-in (#297, 199 loci, 5 to 50% second allele) moves no row under any option: at 51 molecules 5% is below the
  floor of 3 fragments, so it cannot tell the options apart.

**Why A still calls some wrong, and what could be coded.** Each wrong read laid whole on the three alleles
(`r3/check331/tell401.py`; bases of Q20 or more):

| | Its bases tell the two apart (always by one change) | They fit both the same | Only bases under Q20 tell |
|:--|--:|--:|--:|
| 87 of the second allele counted ALT | 52 | 34 | 1 |
| 186 of the second allele counted REF | 122 | 61 | 3 |

- The 122 are all at deletions: molecules without the deletion, with one other base changed inside the bases it would remove.
  REF is the call RJ-24 gives at deletions of 50 bases or more (35 of them). The other 87 are at shorter deletions, where
  the label "wrong" is this test's, not a rule's: to be decided apart.
- Of the 52, 42 are at eight insertions where the second allele is never looked for as such: the search takes only a read that
  spells every base of the ALT's window (the insertion, the repeat it sits in, the flanks) at Q20 or more, and 8 bases past
  it (`carrier::placed_reads`). At the insertions of 50 bases or more no more than one molecule does (32 reads). At a 36-base
  insertion in a 40-base repeat the window is 80 bases: one molecule does, while ten reads show the changed base. The other
  10 are one to three reads at a site.
- **What if the search went base by base** (`column401.py`, no engine change, blind to the labels): a confident change inside
  the inserted bases on 3 fragments and 5% of those reading that base. Of the 81 wrong ALT reads at the 30 insertion rows, 43
  show such a change, 27 cannot tell and would be partial (RJ-25), 11 stay ALT. With no second allele it finds nothing: all
  12,938 true ALT reads stay ALT. Beside a second allele of 30 molecules, 46 of 626 true ALT reads cannot tell either.
- Not measured: errors of a panel that recur in a repeat, patient rows, the time it takes. It is a change of its own, not an
  option of #401: the share it asks is the ALT's under A and E alike.

**RNA.** The judge refuses RNA mode. The 33 FORTE runs counted by it in DNA mode (94 rows, MAPQ 1, spliced reads in depth only)
move no row under B to E, but only 10 presence tests ran. The options have to be run again under #333.

**Not seen:** errors a panel's library makes in repeats (the donor's errors are kept by cycle, not by context); UMI consensus.

## 6. The search for an unlisted allele, base by base (bar fixed 2026-12-31, before any number)

**Question.** Where does the judge look for an allele nobody listed that is the row's ALT with a change inside the ALT's own
bases? Today one read must spell the whole window. Section 5 shows alleles that ten reads show and no search meets.

| | The search |
|:--|:--|
| S0 | As today |
| S1 | Also base by base: each read that fits the ALT better than REF by one base or more is laid on the ALT; a changed base inside the ALT's own bases, on 3 fragments and 5% of those reading the ALT's base there, proposes the ALT with that change |
| S2 | S1, and a gap or extra bases, where every place they can sit is inside the ALT's own bases (else it is another length of the repeat, RJ-36) |
| S1r, S2r | S1 or S2, and at a long insertion (RJ-23) a read that ends before the change stays ALT: REF's reach rule, on the ALT's side. Added 2026-12-31 after S1 and S2 failed mark 4 |

- The search proposes only. The judge's presence test (RJ-25, `told`) decides, as for every found allele, and a read that fits
  both stays partial evidence. No new floor, size limit, flag or column.
- Every row whose ALT writes bases of its own: insertion, delins, MNV. Judge path. RNA with #333.
- Not in it: a changed base inside the bases a deletion removes (REF's side; RJ-24 from 50 bases on, to be decided apart below).

**Pass marks.**

1. Control: S0 gives develop's counts in every row of every set.
2. Deep reads: second-allele reads counted ALT fall in every mix that has one near the ALT, and rise in no class.
3. Deep reads with no second allele: at most 0.1% of the true ALT reads leave ALT.
4. HG002 truth sets: a class fails where true ALT reads lose more than 0.5 points and 2 reads, save reads whose own confident
   bases contradict the given ALT. Every read that moves is laid on the ALT to say which it is.
5. Patient sets (IMPACT, ACCESS, WES): every moved row is explained by its reads; no row gains ALT; no matched normal gains ALT.
6. Errors of a panel: each allele the search adds on a patient set is listed by its share, its strands and whether it lies in
   a repeat. Alleles that look like errors (one strand, or the same base next to a run) are counted against the search.
7. The contract tests pass.
8. Speed: no arm more than 3% slower in solo CPU on runs of 5 s or more.

Then options A to E of the share are run again on top of the search that passes.

Cannot see: a real second allele in a patient (no truth there); RNA on the judge (#333).

### Results (2026-12-31): the search works on deep reads and fails marks 4, 6 and 8

| Mark | S1r | S2r |
|:--|:--|:--|
| 1 Control: S0 equals develop | passes: 40,441 rows and 15.7 million read calls (the structural set is not in this check) | same |
| 2 Deep reads, second allele counted ALT (288 today) | 206; falls in three mixes, the two mixes with the ALT nearly pure do not move | 147; same |
| 3 No second allele: true ALT reads that leave ALT | 0 of 39,587 | 0 |
| 4 HG002 truth | **fails** at long insertions (below) | **fails** |
| 5 Patient sets, 23,478 rows | 8 rows move, 12 ALT reads turn partial, no row gains ALT | 9 rows, 10 reads, no row gains ALT |
| 6 Errors among the alleles found | **fails**: 15 of 38 HG002 finds with a label are errors (24 have none); in the patient sets 41 proposed, 11 kept, one of them on one strand | 15 of 41 (26 have none) |
| 7 Contract tests | pass: Rust 671; Python the same failures as without the search | same |
| 8 Solo CPU | patient runs −1.6 to +1.8%; HG002 **+12 to +51%** | patient −2.6 to +1.8%; HG002 **+13 to +97%** |

**Deep reads, by mix** (section 5's set; second allele counted ALT, today / S1r / S2r): no ALT 87 / 62 / 44; ALT 1% 64 / 33 / 24;
ALT 5% 137 / 111 / 79; ALT nearly pure 106 and 170, unchanged, because the second allele is under the 5% there. True ALT reads
at 6 in 600: 358 / 356 / 356. The fall holds at a minimum base quality of 0, 10 and 30 (measured with S1 and S2).

**HG002 truth** (c246, tr and the structural set, 17,580 rows, at most 29 of them in more than one set; 31,493 true ALT reads counted ALT today):

| | S1r | S2r |
|:--|--:|--:|
| True REF reads counted ALT (77 today) | 28 fewer | 29 fewer |
| True ALT reads that leave ALT | 74 | 75 |
| True REF reads that leave REF | 10 | 10 |
| Worst classes, true ALT counted ALT: INS 50-299 (c246) | 53 to 48 | 53 to 48 |
| INS 50-299, 300-999, 1 kb+ (tr) | 526 to 516, 289 to 278, 87 to 83 | 516, 278, 82 |
| INS 300-999, 1 kb+ (structural set) | 818 to 795, 978 to 964 | the same |

**Correction (2026-12-31): the same reads, scored by their own bases.** The table above scores against the copy a molecule
came from. gbcms counts what a read shows, and mark 4 leaves out reads whose own bases contradict the given ALT; that was not
applied. Read by read under S1r (the table is the scorer's net count, so its sums are smaller; `r3/check331/own401b.py`):

| Reads that leave ALT | Show a base that is not the given ALT's | Fit the given ALT and the found allele alike |
|:--|--:|--:|
| 97 of the ALT's copy | 38 | 59 |
| 42 of REF's copy | 31 | 11 |
| Together | **69: right to leave ALT** | **70: nothing in the read speaks against the ALT** |

So mark 6 (is a recurring base an error or an allele) is not a fault for a genotyper: the base is there either way. What stays
open is the 70, the false find in one patient row (a spelling no read shows), and mark 8. Mark 4 per class is not redone.

**Why it takes true ALT reads.** In the labelled finds the reads that show the change belong to the other copy (a real second
allele: 23 under S1r, 26 under S2r) or to the ALT's own copy (an error that recurs: 15). Both have 3 fragments and 5%.
Under S2r 6 of the 15 errors sit beside a run of 7 bases or more of one base. One strand alone does not part them: 8 of the
15 errors are on both strands, and 2 of the 26 real alleles are on one.

**Patient rows.** In all but one the moved reads fit both alleles or show the other one. In one delins 8 ALT reads are lost to a
false find: the sample also has a deletion of 226 bases that ends there, and the search writes its reads as a change inside the
ALT. This is the largest move of the patient sets.

**The reach rule (the "r").** Without it S1 and S2 lose 213 and 220 true ALT reads on c246, tr and sub61 in place of 51 and 52. By itself it
moves one row of HG002 and no patient row. It applies only where an allele the search found ties with the ALT: widened to every
unlisted allele it breaks four contract tests (RJ-27).

**Structural set** (HG002, 13,472 rows; it contains all of sub61): 35 rows move under S1r and 36 under S2r, all insertions. S1r: ALT
down 97 reads and up 12. No row with 5 ALT reads or more goes to 0.

**Options A to E on top.** A and E stay the lowest in every mix (S1r: 62, 33, 111). B, C and D take the 5% of the larger allele, so
most of the found alleles fail the test and the gain is lost (B under S1r: 180, 119, 207).

**What this cannot see.** A real second allele in a patient; errors a panel makes that this public set does not have; RNA
on the judge (#333).

## 7. The search again, scored by what each read shows (bar fixed 2026-12-31, before any number)

**Why again.** Section 6 scored a read against the copy its molecule came from, and asked whether a recurring base is an error.
gbcms counts what a read shows. What a read shows is decided already: an SNV by the read's base at the site (RJ-28); at a deletion
of 50 bases or more a read that spells another allele is never ALT, and one that stops before the difference is partial (RJ-24); a
read that fits two alleles alike is partial (RJ-25). Open is only that an unlisted allele inside a long ALT is not looked for.

| Version | A read that shows the other base | A read that fits both |
|:--|:--|:--|
| **P** (`subp`; with gaps `allp`) | partial | partial, as RJ-24 and RJ-25 decide today |
| O (`subo`, `allo`), for comparison | partial | keeps the call it has without the search |

**One change to the search, in both.** A read is a witness of a change only where it is a molecule of the ALT by the rule the guard has
for its own (`PLACED_CHANGES`): at most 2 changes outside the ALT's own bases. Section 6's false find in a patient row came
from reads of a 226-base deletion, which fit the ALT with about 20 changes. No new floor, size limit, flag or column.

**Pass marks.**

1. Control: off gives develop's counts in every row.
2. Deep reads: second-allele reads that show their base and count ALT fall in every mix whose second allele passes the 5%, and rise in none.
3. Deep reads with no second allele: at most 0.1% of the ALT reads leave ALT.
4. HG002, by the reads' own bases: every read that leaves ALT either shows a base that is not the ALT's, or (P) fits a found allele as
   well. None fits the ALT better. P's reads that fit both are counted apart: that is the price of the decided rule here.
5. Patient sets: every moved row is explained by its reads; no row gains ALT; no matched normal gains ALT.
6. Every allele that takes a read is shown by at least 3 fragments that are molecules of the ALT (the witness rule), checked outside the
   engine. Whether its base is an error is not asked.
7. The contract tests pass.
8. Speed: no arm more than 3% slower in solo CPU on runs of 5 s or more.

### Results (2027-01-01)

Measured on a build of its own (`plan670/src_s401`, never merged). The marks below are those of **`allo`**: changed bases, gaps and extra
bases; a read that fits two alleles alike keeps its call (O). Whether a tie stays ALT (O) or is partial (P) is open: second table.

**Deep reads, scored by what each read shows** (`r3/check331/tell401.py`, bases of Q20 or more; the mixes `absent`, `rare` and `low`, whose
second allele passes the 5%). Of 4,136 reads of the second allele that show its base, this many count as ALT:

| Type | Reads that show the other base | Count as ALT today | Under `allo` |
|:--|--:|--:|--:|
| SNV | 509 | 0 | 0 |
| DEL (1 to 299) | 1,737 | 14 | 14 |
| INS 1-9 | 557 | 10 | 10 |
| INS 10-49 | 583 | 20 | 0 |
| INS 50-299 | 202 | 114 | 9 |
| delins | 548 | 14 | 1 |
| **All** | **4,136** | **172** | **34** |

The 14 DEL reads are one or two reads per mix at nine sites, each one change from the ALT (the second allele's deletion is one base longer).

**P against O:**

| | Today | O: a tie keeps its call (`allo`) | P: a tie is partial (`allp`) |
|:--|--:|--:|--:|
| Reads that show the other base and count ALT | 172 | 34 | 32 |
| Reads of the second allele that fit both (they stop before the difference) and count ALT | 113 | 113 | 50 |
| Reads of the second allele told only by bases under Q20 and count ALT | 3 | 3 | 0 |
| **All reads of the second allele that count ALT** | **288** | **150** | **82** |
| True ALT reads counted ALT at depth, `rare` and `low` | 2,224 | 2,224 | 2,180 |
| HG002 (batch set, 5,026 rows): rows whose ALT count falls to 0 | | 0 | 13 |
| HG002 c246, tr and the structural set: true ALT reads counted ALT | 31,493 | 31,471 | 31,171 |

**Corrected 2027-01-01, later the same day.** The first text weighed P by the first line alone (2 reads fewer than O) and took O for it.
P takes 68 more reads of the second allele out of ALT, for 44 true ALT reads of 2,224. In the patient sets neither version moves an ALT
read. The 13 rows are insertions of 100 to 1,872 bases, and in none of them does an ALT read of today show the base that tells the ALT
from the other allele (`r3/check331/zero401.py`): every one fits both, or shows the other base. Their reads become partial, not REF.
P is also what RJ-24 and RJ-25 decide for every other tie. P on the final build, and its speed, are not measured. The 8 reads O takes from the ALT's copy
on tr all show a base that is not the ALT's.

**Decided 2027-01-01: a read that fits the ALT and a found allele alike is partial (P), with no exception for an allele that no counted read
can reach.** The limit below was measured and not taken.

**The 13 rows, read by read** (public HG002; `rows13.py`, `rows13b.py`, `reach401.py`). An ALT read of a long insertion holds its left end, so it
reads at most 150 bases in. In 7 rows the only found allele first differs past that (149 to 1,872 bases in), in 4 rows one allele is in reach and
another is not, in 2 rows it is in reach. In 8 rows an allele found comes from the sample's other copy (v5.0q assembly); in 2 it is another unit of
the repeat; in 3 it is a base after a run of 20 or more A or T, on one strand only and on neither copy (a read error, by my reading).

| | P (decided) | P with the limit (not taken) |
|:--|--:|--:|
| HG002 batch set: ALT reads that turn partial | 310 | 182 |
| HG002 batch set: rows whose ALT falls to 0 | 13 | 2 |
| c246, tr, structural set: rows whose ALT falls to 0 | 3, 7, 20 | 0, 0, 5 |
| Deep mixes: reads of the second allele that count ALT | 82 | 82 |
| Deep mixes: true ALT reads lost, of 2,224 | 44 | 44 |

The limit: a found allele holds a read back only where the longest read could hold its first difference and 24 bases past it, counted from the
anchor (RJ-24's measure for an unlisted unit count: past it "nothing is held and the counts stand"). Worked out from the saved reads, not built;
the same script gives P's own counts exactly. Reads given back in the truth sets, where the truth holds one insertion at the position: 173 of the ALT, 4 of REF's copy. Where it holds two, 46 more carry an insertion, but the label does not say which one (corrected; first given as 219 and 4). Not the same as at a long
deletion: there no read sees the other allele, here reads at the far end do, and they are depth only (RJ-23).

**Two insertions at one position.** In 7 of the 13 rows the truth holds two different insertions there (genotype 1|2), and our list held one of
them, so the other counted as unlisted. Run at chr4:29731596 with both listed, both read paths, search off: 0 ALT and 25 or 26 partial on each
row (RJ-25 on listed alleles); with the one listed, 24 (rules) or 25 (judge) ALT, `vaf` 1.0 for an allele on one copy. So with the limit the
count would depend on whether the second allele is listed, as RJ-24 decides for unit counts; always partial gives the same answer both ways.

Read by read with both listed (sequence judge, search off, the 7 positions): 41 reads are ALT in one row, and every one of them is partial in the
other; none is ALT in both. Example chr2:241820036 (285 and 627 bases, first difference at base 84): 5 reads ALT and partial, 8 partial and ALT, 1
partial in both, 2 neither and partial, 7 REF in both. The rules path's read log does not show partial, so this is not checked there.

**Internal data** (`ins401.py`, totals only, search on, a tie partial, against search off; twin arms left out). Insertions of 10 bases or more: 104
rows, 71 variants, 10,639 ALT reads (IMPACT 99 rows, WES 5, ACCESS 0); the longest is 90 bases. The search proposed another allele in 11 rows; no
ALT read changed. Reads there are 100 to 125 bases long, so
one variant of the 71 is longer than a counted read can show (`ins401b.py`). No ALT read moves.

**Two insertions at one spot, internal tumours** (`pair401.py`, `loo401.py`, totals only). 10 IMPACT BAMs hold two or three insertions of 10 to 90
bases that start 2 to 39 bases apart: 18 pairs, 17 with ALT reads on both. Each pair was counted with both listed, then with each one alone, on the
judge with the search off and on, and on the rules. ALT is the same listed alone or together for every insertion on every path (judge: 1,710 ALT
calls); no read is ALT for both; no read is ALT alone and partial beside the other. So the internal data holds no read on which the exception for
reach would act, and it stays out.

Side effect, older than this search and not part of this decision: with the other insertion not listed, reads that cannot tell, or that show the
other, can count REF. Judge with the search: 740 reads over 17 rows; the largest move is VAF 0.094 to 0.075. Listing both gives the right REF. Parked.

**The 44 true ALT reads** (`lost44.py`, `reach401d.py`): 43 fit both alleles (they end before the difference, or do not read it at Q20), beside 66
reads of the second allele that fit both too. One shows the ALT's base, 32 bases from the read's end; the engine read 111 of its 151 bases.
Likely RJ-13's cut of a clip past the fragment's end, measured without the insertion's length: not checked, parked.

**Share rules on top of `allo`** (reads that show the other base and count ALT, `absent` + `rare` + `low`): A 34, B 387, C 365, D 577, E 34.

**Pass marks, `allo`:**

| Mark | Result |
|:--|:--|
| 1. Off gives develop's counts | passes (40,441 rows; deep sets equal) |
| 2. Wrong ALT reads fall at depth, rise in none | passes: absent 52 to 10, rare 46 to 7, low 74 to 17; `loh` and `lohA` unchanged (second allele under 5%) |
| 3. No second allele: at most 0.1% of ALT reads leave | passes: 0 of 39,587 |
| 4. HG002: a read that leaves ALT shows a base not the ALT's | passes: 69 reads leave ALT (c246 40, tr 8, structural set 21) and all 69 show another base. Net against the copy a molecule came from: c246 0, tr 8 and the structural set 14 fewer true ALT reads, each with a base that is not the ALT's; REF counted ALT falls from 77 to 50 on c246 |
| 5. Patient sets | passes: 0 ALT reads move in 23,478 rows; 2 IMPACT rows lose 4 REF reads to partial and in 1 more a read goes from neither to partial (corrected, section 9); ACCESS 3,611 and WES 354 rows: 0 move. Section 6's false find is gone |
| 6. Each accepted allele on 3 fragments or more, outside the engine | passes: 3 to 71 on c246, tr and the structural set, 6 or more on the patient sets. Read as: nearer the found allele than the ALT, and nearer the ALT than REF. "At most 2 other changes" cannot be checked base by base, since a neighbour's gap is one change to the engine and many bases to the check |
| 7. Contract tests | pass: Rust 671; Python 3,703, the same 9 failures as without the search |
| 8. At most 3% slower | **fails on the public sets.** Patients pass: ACCESS -0.9 and -0.3%, IMPACT +0.4, 0.0 and +2.1%, WES -0.2% (1.1 s). HG002 slices +20.9%, c246 +10.2%, tr +27.1%, deep `hom` +29.1%, deep `low` +49.9% (solo CPU, median of 3, 7 to 67 s) |

**Speed-ups made on the way, each exact.** The first build of O cost +29% on tr, all of it in building the site a second time. Now a found
allele is weighed only where 3 fragments may show it, and the second site is built only when a read asks for it. Equal read by
read: 868 runs of the patient and HG002 sets (15.4 million read calls), c246, tr and the seven deep mixes.

**Why it is still slow.** The public sets hold only indels, delins and MNVs, in repeats or at 600 molecules a site; a panel is mostly SNVs, which
the search skips. Deep `hom` has no second allele, builds no second site, and still costs 29%: that is the search itself, which lays
every read on the ALT. On tr the cost is the second site, most of it in two insertions over 1,000 bases. Product code must
solve both before this can be the default. Not compared with the C++ tool.

**What this cannot see.** A real second allele in a patient; RNA on the judge (#333); the structural set under `subo` and `subp`
(stopped to free the machine; `allo` is the version that stands).

## 8. The share: option A stays (decided 2027-01-01)

The share stays as it is: 3 fragments or more, and 5% of the fragments of the allele the found one is nearest. All five options were run again with
the search on and a tie partial (`allp`, the decided rule), since sections 4 and 5 were measured without them.

**Known molecules** (section 5's mixes; `share401t.py`). A equals the saved run.

| | A | B | C | D | E |
|:--|--:|--:|--:|--:|--:|
| Reads of another allele counted ALT (`absent` + `rare` + `low`) | 82 | 506 | 450 | 701 | 82 |
| True ALT reads counted ALT (the same three) | 2,180 | 2,228 | 2,188 | 2,232 | 2,180 |
| Reads of another allele counted REF (`loh`) | 186 | 186 | 229 | 229 | 229 |
| Reads that move with no second allele (`clean`, `hom`) | - | 0 | 0 | 0 | 0 |

**HG002** (`share401q.py`, `share401x.py`). The options differ at 4 rows of the structural set and at none of the other sets; one row moves:
chr4:660975, (RD, AD, partial) (0, 19, 12) under A and (0, 29, 1) under the others. The truth holds the insertion on both copies. Of the 89 reads over
the spot, 82 fit the ALT better, 7 fit both the same and none fits REF better, so VAF 1.0 is right. The rules path counts (18, 23, 39) there, VAF 0.56,
and 17 of its 18 REF reads fit the ALT better.

**Internal data** (`share401q.py`, `int401*.py`; IMPACT, ACCESS, WES; 799 runs, 21,440 rows, 717 presence tests).

- Rows where a read moves against A: B 1, C 1, D 10, E 0. An ALT count moves only under D: 4 rows, 3 variants (one counted in two runs), 37 reads from
  partial to ALT.
- What the reads of the 3 variants show. A 16-base change: a real second allele, the ALT with another last base, in 24 fragments on both strands; A is
  right. A 19-base deletion: 3 reads that show one other base, partial under A and ALT under D; A is right. A 1-base deletion beside a run of 9 T: see
  the fault below.
- Insertions of 10 bases or more (104 rows; the longest 90 bases), each read laid whole on both alleles: 13 of 35,588 REF calls of the rules path
  fit the ALT better, 0 of 35,588 of the judge. HG002's fault on the rules path is not seen here, and no insertion here is as long.

**Fault found, parked: nearness is counted place by place.** In the third variant 4 fragments spell, as far as the reads show, the ALT with one T more.
That is one change from the ALT (121 fragments) and two from REF (22). `carrier.rs` (`source`, over `apart`) compares the window place by place, so the
added T shifts every later base and REF is the nearest. Against REF's 22 the allele passes; against the ALT's 121 it would need 7 and fail. 28 reads,
most likely true ALT, stay partial (VAF 0.81 against 0.84). Read from the code and the reads; no change was tried. It is a fault of the measure, older
than this ticket, and needs its own ticket. None of B, C and E mends it.

**What this cannot see.** RNA under the judge (#333: run the options again there); how many other rows the fault touches; a tumour whose molecules are
known. The line itself (one fragment more or less) is section 10.

## 9. The release: the search goes in 6.8.0 (decided 2027-01-01)

**Decided 2027-01-01: the search for unlisted alleles (`allp`: changed bases, gaps and extra bases; a tie is partial) goes in 6.8.0, before the
sequence judge becomes the DNA default (#331).** The other choice was after 6.8.0.

**Why.** At insertions and complex changes the judge without the search counts more wrong ALT reads than today's default does, so the new
default would be worse there than the old one until the next release, and the counts would change twice.

**Known molecules** (`rel401.py`; section 5's mixes `absent`, `rare` and `low`; 80 public places, 4,780 reads of an allele nobody listed):

| | Today's default (rules) | Judge, no search | Judge with the search |
|:--|--:|--:|--:|
| Reads of the unlisted allele counted ALT | 137 | 288 | 82 |
| of them at insertions of 50 to 299 bases | 96 | 221 | 50 |
| of them at insertions of 10 to 49 bases | 2 | 21 | 0 |
| of them at delins | 1 | 15 | 1 |
| of them at all other types | 38 | 31 | 31 |
| True ALT reads counted ALT | 2,158 | 2,224 | 2,180 |

Example (chr3:5835398, 36 inserted bases; the row lists T at the 18th, the sample holds A there; 23 reads, true ALT 0): ALT 2, 11 and 0.

**Internal data** (21,440 rows; search off against `allp`). No ALT read changes. 5 REF calls turn partial, in 2 IMPACT rows of one BAM; in a third
row 2 reads go from neither to partial. ACCESS and WES: nothing moves. Section 7 first said 3 rows for the REF calls; it is 2.

- The 2 rows are two listed FLT3 duplications of 21 and 36 bases. The 5 calls come from 4 reads. The reads carry another
  duplication there that nobody listed: its extra bases, absent from REF there, are in 14 reads of 12 fragments, on both strands.
  Without the search the judge knows only REF and the listed alleles, so REF is the least bad fit. With it, 4 of the 5 calls fit
  the unlisted allele better than REF and 1 ties (`ref2part.py`, `ref2part2.py`, `ref2part3.py`).
- Three of the 4 reads show the other duplication clearly, over 7 to 25 bases; the fourth shows 2 of its bases.
- Not all are caught: in each row 1 of the 14 reads with the extra bases still counts as REF.

**Cost.** The search exists only in a measuring build. The contract tests of the final build give the same with the search and without it (Rust 671
pass; Python 3,717 pass, and the same 3 fail, which the test copy causes). Speed (solo CPU, search against none; median of 3, ACCESS's second run of 9):
IMPACT +0.7, +0.3 and +2.2%; ACCESS -0.3 and +2.2%; WES -0.6%; HG002 slices +10.6%, c246 +8.7%, tr +13.3%, deep `hom` +16.7%, deep
`low` +60.9%. Mark 8 (3%) fails on the public sets, so the product code must be faster than the measuring build.

**Before it lands:** the speed bar above on every set; the ACCESS cell of 20,000 rows on one BAM again against the C++ tool (bar 1.5; 1.41 without the
search); red tests first; the counts of this section again on the product build.

**What this cannot see.** RNA (#333: run sections 5, 8 and 9 again there); how today's default counts the 5 FLT3 reads.

**Fault found, parked: one base of a built allele.** At the 21-base row above the search writes the unlisted 33-base duplication with an A where all
12 fragments show G. It changes the direction of none of the 5 calls. The cause is not looked for; it must be understood before the search lands.

## 10. The line: it stays sharp, with no note (#306, decided 2027-01-01)

**Decided 2027-01-01: an allele nobody listed is present from 3 fragments and 5% on, and absent below. Rows near the line get no note.**
One fragment can change the calls of many reads at once. That is accepted, because it is rare in our data and no other way measured removes it.

**The ways measured,** all with the search on and a tie partial (`allp`):

- keep the line;
- keep it, and name the rows near it in `gbcms_diagnostic`;
- two lines: one fragment below the line only the reads that fit the found allele better than the ALT and REF leave them; at the line
  the ties leave too. This is the middle zone of section 2. The ticket's graded share comes to the same under the judge, because the reads
  that spell the allele are partial already. Two thresholds with a memory (hysteresis) have no meaning in a single pass.

**The line moved by one fragment** (`near306.py`, `cliff306.py`; the presence test. The error census moves with it in this build, but
the judge never runs it, so this table says nothing about its line; that is below). A run was counted
again where a test sits on the line or one short of it, or where the log does not hold the test. The others cannot change; 83 of them
were counted again all the same, and none does.

| | Rows | Change, one higher | Change, one lower | VAF by more than 0.01 (both) |
|:--|--:|--:|--:|--:|
| IMPACT | 19,995 | 7 | 14 | 1 |
| ACCESS | 1,105 | 1 | 2 | 0 |
| WES | 340 | 0 | 0 | 0 |
| HG002, seven sets of hard places | 4,779 | 43 | 48 | 50 |

The internal rows are 21 different ones of 21,440; the one that matters goes from VAF 0.32 to 0.39.

**The other two ways** (`flag306.py`, `two306.py`):

- **A note** marks 38 internal rows. 17 of them change under neither line, 20 change by 0.01 or less, 1 by more. On HG002 it marks 170
  rows, of which 76 change, and misses 12 that change.
- **Two lines** keep 35 of the 41 jumps of more than 5 reads (internal and HG002). 53 reads in 9 internal rows turn partial, and 29 ALT
  reads on HG002.
- **The older naming ideas** (`tied-listed-reads.md`, part 3 and its open question) are not built: a name from 3 reads on, without the 5%,
  marked 19 of 631 matched-normal rows, 18 of them on under 2% of the reads.

**Example** (`drop306.py`; HG002 chr1:217727247 C>CAAAAAT, the reads as sequenced). The molecules hold the insertion and, 38 bases past it, a C in
place of an A. 10 fragments show both; 3 of them hold the whole stretch with no base under Q20, so the row sits on the line. (REF, ALT,
partial) is (16, 0, 16). With any one of the 3 taken out it is (16, 10, 0), VAF 0 against 0.38. With two lines the jump comes one fragment lower and is as big.

**The line against known truth** (`truth306.py`, `deep306.py`):

| | One lower | As it is | One higher |
|:--|--:|--:|--:|
| HG002 `c246`, `tr`, `sv` (17,580 rows): true ALT reads counted ALT | 31,020 | 31,171 | 31,388 |
| The same: REF reads counted ALT | 48 | 48 | 55 |
| Section 5's mixes: reads of another allele counted ALT, of 4,780 | 82 | 82 | 93 |
| The same mixes: true ALT reads counted ALT | 2,180 | 2,180 | 2,183 |

One higher keeps 217 more true ALT reads on HG002 (0.7%) and lets more wrong ALT reads in, in both tests. The scorer goes by the molecule's copy, so
the 217 can hold reads like the example's, which this rule makes partial; how many was not counted. The 3 and the 5% were not open here (section 8).

**The line of 2 in the error census: kept at 2 (decided 2027-01-02).** This is the line #306 was written about: a wrong base that repeats
on 2 fragments and 5% is another allele's (RJ-26). Only the rules path uses it, which is today's default and RNA. The sequence judge did
not run it once in 806 DNA runs, so it ends for DNA with #331. On the rules path (`census306.py`, from the logs of section 4):

| | Rows | Rows with exactly 2, where 2 is the line | Change, both lines one higher | VAF by more than 0.01 |
|:--|--:|--:|--:|--:|
| IMPACT | 20,471 | 15 | 5 | 2 |
| ACCESS | 629 | 0 | 0 | 0 |
| WES | 340 | 0 | 0 | 0 |
| RNA, FORTE | 68 | 0 | 0 | 0 |
| HG002, seven sets of hard places | 4,779 | 89 | 54 | 52 |

The changes are the most this line can do: section 4's run moves both lines at once, and 3 in place of 2 was not measured alone. The
build does not take this line below 2.

**What this cannot see.** RNA (#333: run this section again there); a third allele in a tumour with known molecules, which HG002 cannot show;
a test of the search that is one fragment short, which the log does not hold (most likely the 12 rows above; not checked).

**Found on the way, parked:**

- **How a fragment is counted toward the line.** In the example 7 of the 10 fragments that show the other allele do not count: 6 have a base
  under Q20 somewhere in the stretch, 1 has its start clipped. This is about the count, not about the line (for #492, the search).
- **The naming scan and long deletions** (`tied-listed-reads.md`, section 7): it reads only the visible end of a deletion that runs past
  its window, so it can name an allele the reads do not carry. It was tied to #306; now #495.
