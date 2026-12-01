---
name: run-length-reads
description: "#334/#333 (reads that end inside a run beside or inside the change): DECIDED as RJ-36, A1 narrowed at every site, plus the MNV part landed as a1q/a1r (bounded read-on, then the mate's call, one final call per read for every output; do not re-measure B, A2, the SNV or MNV arm, A1 as built, a1p or a1m); an SNV row that moves only in RD or antisense depth beside a changed cis delins row is the multi-allelic REF guard, a known effect (do not re-trace)."
metadata:
  type: project
---

The rule is RJ-36 in `docs/reference/read-judgment.md` (with its evidence paragraph). The plan, with every run,
build and trace, is `docs/harness/plans/334-run-length-reads.md` (§3; §7 from 2026-11-25).

## Decided: A1 narrowed, at every site (operator, 2026-11-26: "A1n", then "Every site")

- Complex windows grow through every run (1 to 6 base unit, 2+ copies, doublets count) on either allele that
  overlaps or touches the change, to one base past its far end; a read short of it is depth only.
- The run-next rule spares a read whose confident base at Q shows the change, so RJ-23's guard credit stays as
  decided (A1 as built overrode it; that class stays open in the register, "RJ-23's guard credit").
- Every site: the judge holds the rules path's windows also where no run lies. The one existing test this changes,
  approved with the choice: `test_reads_ending_inside_a_delins_count_alike_on_either_allele`, (20, 20) to (10, 10)
  (the rules path already gave (10, 10)). The 4 Rust geometry tests were approved on 2026-11-25.
- Not taken, all measured on every data type: B, A2 (fails the speed floor), the SNV arm (3.6x to 4.7x CPU, FN +68
  on HG002 RNA past A1n), the MNV arm (loses oracle-ALT reads at MNV calls), A1 as built.
- Decided at landing, after the measured outside review (operator, 2026-11-27): a read of the longer allele that
  ends inside the length difference is depth only, because each allele holds its own window to its own base past
  the run ("Close it in code"; it was a named limit under the A1 scope of 2026-11-25). At an MNV beside a run, a
  read whose bases are the plain block's counts as RJ-4's plain read, ALT in both paths, whatever its CIGAR ("By
  bases: ALT in both"). The review's other confirmed gaps are fixes to meet RJ-36 as written ("Fix all 7,
  re-measure all"): `d334/review_probes/SUMMARY.md`.
- Decided after review c (operator, 2026-11-27 to 2026-11-28; `d334/review_probes/c/SUMMARY.md`): an MNV read whose
  bases are the plain block's counts ALT in both paths, whatever its run length beside the block and wherever its
  CIGAR puts the gap ("ALT in both"). The judge holds the rules path's windows at pure indels too; RJ-36 (3)'s text
  is fixed to say so ("Fix the text"). A longer-allele read that ends in a run starting past the shared core still
  counts, a named limit in RJ-36 ("Named limit"). The judge's DP equal to the rules path's is accepted. No guard hook
  for `find` from the harness root for now ("Not now").
- Decided after fix round 3 (operator, 2026-11-28 15:15: "Go with recommendations"): at an MNV beside a run, a read
  that holds the whole block counts by the block's bases alone (RJ-4's plain read): the ALT block ALT, the REF block
  REF, whatever its run length, however far it reads past the block, and whatever its CIGAR. A listed row that spells
  the read's run length still takes it. RJ-36's growth stays for delins. Round 3 and round 4 are both measured on
  every data type before the landing.
- Reversed after the measure (operator, 2026-11-28 23:19: "Another allele"): at an MNV beside a run, a read whose
  gaps change the run's length is another allele in both paths (RJ-36 (1), RJ-9), whatever its CIGAR; a read that
  spells the ALT or REF haplotype exactly still counts by its bases whatever its CIGAR; plain reads keep RJ-4. Why:
  on HG002 DNA "ALT in both" and "block bases only" moved 0 true rows and added +363 (rules) and +1,005 (judge) ALT
  reads on false MNV partners, above develop (2:120704164: truth ATG>ATTT, 4 T; partner ATGT>ATTT, 3 T; 71 truth reads
  counted ALT for the partner). How to apply: never count a read with another run length ALT for an MNV, and measure a
  count rule on HG002 DNA's false partners (`d334/m334/bin/m334_add.sh`) before recommending it.

- Landed (operator, 2026-11-30: "Build fix, measure", then "Land a1q"): at an MNV beside a run, a read whose bases near
  the run fit both lengths is read on to the first confident, unmasked base where the allele as it is and the one
  with the run changed differ, stopping at its own next splice or gap (the fixed 2-base look missed masked and
  low-quality edges: 32 HG002 false ALT reads traced). A read no base tells takes its mate's call at the row (mate
  partial: partial; mate's call equals the read's block call: that call; otherwise depth only). Not taken: a1p (such
  reads by their block bases: patients +8 / +2 false ALT at partners, HG002 DNA del+1 +18 / +7) and a1m (depth only:
  loses 37 / 45 patient ALT reads whose mates call ALT). How to apply: the patient oracle reads each read's last
  `read call` trace line, so a step that changes a read's call after the loop must write that line again in full
  (a1q's first build did not, and its patient table equalled a1m's).
- Fixed after review d (operator, 2026-12-01: "Ok go with recommendations"; build a1r): one final call per read,
  which every output reads (row counts, per-transcript counts, ASJD, antisense tallies under enforcement, the trace's
  last line); on the rules path the sibling guards weigh an untold read as its block's call, and the REF guard also
  claims reads the MNV reads by an ALT block (in its run or with another run length). How to apply: a step that
  changes a read's call must reach every consumer of that call (grep `classify_read` and `row_call` callers), and a
  rules-path change is probed with the MNV's component SNVs listed (siblings told), not only alone.

**Why:** the options took two days of builds, HPC batches and traces; the numbers are in RJ-36's evidence.
**How to apply:** the landing is branch `feature/334-run-length-reads` (worktree `334-land`, `d334/patches/
a1r_fix5b.patch`), with an outside review measured before any PR. Re-open an option only if the operator asks. RNA VAF
is read with `d334/bin/rna_vaf334.py` (AD/(RD+AD)), never the scorer's ALT/DP `vaf_med`. The HG002 RNA rows are
`hpc/kit/local/hg002_rows/h333/all/rows.tsv` and the arms tree is `d334/rna_tree/<chunk>/<arm>` (links to
`hpc/out/hg333_<build>`): never search the harness for them.

## Known effect: SNV rows move through the multi-allelic REF guard

When an option changes how a co-annotated complex row judges a read, an SNV row whose REF window holds that row's
change gains or loses that read as REF (`sibling_claims_ref`, engine.rs). Only RD and antisense depth move; AD
never does, so FN and FP do not change. Traced on HG002 RNA 2026-11-26 (job 14261698): all 92 changed SNV rows,
every moved read (B 742, A1 and A1n 24), tied to 41 `cis` delins rows in run category "grown".

**Why:** the no-run bar flagged these rows as outside the class, which the stop rule sends to the operator; the
trace cost an HPC job and an afternoon. **How to apply:** before tracing an SNV row that moves, check its fields
(AD unchanged) and whether an in-class sibling's change lies in its REF window: `d334/bin/norun334.py` sorts the
changed rows (92 of 92 traced rows match). Trace only rows it leaves unexplained. Related: [[decided-counting-rules]], [[genotyper-not-caller]].
