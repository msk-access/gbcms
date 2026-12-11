# #335 source fixes: the BAM sort-order check (A) and the judge's verdict cache (B)

Status: draft, revision 3 after the second review (2026-11-17; operator: "I would solve it at the source ...
make a plan accordingly, review it and then fix things based on the review"; "this is also for s3"; on the
second review: "Accept all defaults") · plan-first (`plan-first.md`); decision protocol
(`.agents/rules/decision-protocol.md`) · base develop 6ffde565 · found in #335 phase 2 (`335-phase2.md`:
S5's review, finding 1; S3b's design stop)
Reviews: 2 (this page, Fable, twice) · New count conditions: 0 · Builds: 3 (`a7`, `f2a`, `f2b`) · HPC batches: 2 (M7, M9)
(testing is counted, not capped)

## 1. The class

Two inputs make a count depend on something other than the reads and the options:
- **A, the file's order.** gbcms reads each bin through the BAM/CRAM index and never checks that the file
  is sorted by position. htslib's region reader stops at the first record that starts past the region's
  end (`hts.c:4141`). So on a file whose records are out of order, records later in the file are missed
  with no warning: today at bin ends, with S5 at every region end. Three routes make such an input:
  - `samtools index` (1.23) indexes an unsorted CRAM, and a region query then returns 0 of 9 reads;
  - on a shuffled CRAM, a failed `samtools index` (rc 1) still leaves a `.crai`, and region queries with it
    return 1 of 40, 0 of 21, 0 of 22 and 0 of 22 reads (review 2);
  - the Nextflow samplesheet's `bai` column (`docs/nextflow/samplesheet.md:20`, `nextflow/main.nf:98-99`)
    takes an index from any path, so an index from another file reaches the engine.
- **B, the judge's verdict cache (finding F2).** The sequence judge keeps each read's call per row, keyed
  on the read's name, flags, position, CIGAR and bases. The call also reads base qualities, MAPQ, the
  AS/XS/NM/YO tags, TLEN and the mate's contig. So a second copy of a read that differs only there gets
  the first copy's call while the thread's 128 MB budget has room, and its own call when it has not. The
  room depends on what else the thread holds, so the count can change between runs, and every speed-up
  that changes the scorer's memory (S3b, the SIMD fill K, faster walks W) moves it. This is why S3b
  stopped (`scratchpad/speed2/s3b/DESIGN.md` §0).

**The principle:** an output depends only on the reads and the options. Fix each at its source: check
the input's contract while records are read; keep only caches whose answer equals a fresh computation.

**Invariants:** 1 (binning invariance) holds on valid input, which no check changes; 3 (output-aware); 7
is not touched (no allele is inferred; a broken file is refused, not mended).

## 2. What already touches it

- **Outside tools** (Fable survey, `scratchpad/speed2/source/survey.md`, sources cited there): no tool
  checks order when it reads a region (htslib, samtools, bcftools, pysam, rust-htslib, GATK4, the C++
  GetBaseCountsMultiSample); only full-pass validators (Picard ValidateSamFile, an index rebuild) see
  every record. The SAM spec makes `@HD`/`SO` optional. No surveyed tool caches a per-read result on a key
  that holds less than the result reads.
- **The code** (Opus research, `scratchpad/speed2/source/code.md`): every count opens the file once in
  `count_bam_binned_core` (`engine.rs:657-668`) before any bin; the only record loop is
  `engine.rs:1188-1206` (S5: `read_regions`, `read_whole`, the fallback). Of the judge's caches only the
  verdict map is impure; the caches outside the judge are not yet read (§4.2).
- **The review of revision 1** (Fable, `scratchpad/speed2/review_source/review.md`). Taken in revision 2:
  the header check refused a valid file; the index check was not researched; A1 does not close class A;
  D7's premise needed evidence (M8); F2-a changes two tests and `--trace`; the effects map, data types and
  register entry were missing. Not taken in revision 2, and how revision 3 handles each:

  | Review 1 item | Revision 3 |
  |:--|:--|
  | A2's cost not measured | taken: timed in M10, beside A7 |
  | read on past the stop record to the end of the inflated BGZF block | taken into A7, which reads on past the stop through the public API |
  | `.crai` slice starts in order per contig (CRAM, index only) | taken as option A8; not measured (it sees a low record moved late, not a high record moved early) |
  | F2-a's own time and peak memory | taken: M11, before D6 |
  | the comment at `decide.rs:1313-1314` (per-transcript counts and ASJD reuse the main call) goes stale | taken: F2-a rewrites it; the RNA consequence goes to #333 (§4.2) |
  | no real CRAM in any measurement | not taken, because the 29 production files M7 counted are all BAM; the tests make CRAMs (§7) |
  | ACCESS not split by generation (XS1 Marianas, XS2 fgbio) | not taken, because order and duplicate records do not depend on the consensus caller's quality model, and M7 found 0 key-sharing records in all 9 ACCESS BAMs |
  | no `--min-baseq` sweep for the F2 tests | taken: the F2 test runs at `--min-baseq` 0, 10, 20 and 30 (§7) |
  | A2, A5, A6, F2-b, F2-c, D1, D2 described, not run | A2 and A7 measured in M10; A5 and A6 stay later prototypes; F2-b and F2-c not run, because F2-a removes the defect at lower cost; D1 and D2 not run, because D0 holds on M8 |
  | no real HG002 row with exact copies drawn out for B | taken: F2-a's worked example adds one HG002 row's counts before and after, from M11 (HG002 is public) |
- **The review of revision 2** (Fable, `scratchpad/speed2/review_source2/review.md`, 8 findings; the
  operator accepted every proposed fix on 2026-11-17). Each is in this revision: A7 and M10 (finding 1);
  M9 and D8 (2); M7's record counts and the raw-record key (4); the missing effects, docs and tests (5,
  8); (c)'s rule on read errors (6); M11, the caches outside the judge and the bytes figure (7); this
  table (3).
- **S5:** its gate passed (2026-11-17: 0 differences on all 18 arms and the four whole logs, S5's log
  rule); its review fixes made the two unsorted-file cases tests that wait for A.

## 3. Measurements (counts only)

| Measure | Result |
|:--|:--|
| Local arms' BAMs (16: patient panel, ACCESS, WES, the gate tier, FORTE x2; HG002 x10) | 16 of 16 `SO:coordinate`; first 10,000 records in order in all 16 |
| Index older than its BAM by file time | 1 of 16 (WES), a valid file (htslib warns) |
| Test BAMs | `tests/testdata` 2 of 2 `SO:coordinate`; 37 of 38 Python test writers set SO; S5's Rust test BAMs have no `@HD` |
| A valid file that says `SO:queryname` (review: records in position order) | `samtools index` rc 0; a fetch returns 20 of 20; develop counts it |
| Sorted made-up files under checks (c) and (d) | 0 breaks: 12 files and 2,400 fetches (research); an edge file with pos -1, ties, no-reference-op records, secondary, supplementary, a 5 kb splice, placed-unmapped, empty contigs, 500 fetches (review) |
| S5's layout with the sorted twin's index (60 made-up files) | whole-bin fetches (develop; S5's CRAM path): (d) stops 51 (in 10 nothing was missed yet), 9 miss records with no word. Per-row regions (S5's BAM path; M10's prototype): (d) stops 37, 22 short with no word |
| Check (d) per fetch against the wide read (A7), review 2's probe (`review_source2/probe/wide_bam.py`), counted again by M10 | the probe's own truth count was wrong (`fetch(until_eof=True)` reads on from where the last fetch stopped), so its 111 is low. M10, with the engine's htslib 1.19.1, a BAM with two starts swapped and the sorted twin's index, 216 fetches: 125 missed records; (d) fired on 28 fetches, on none of the 125; A7 fired on 166, all 125 among them; 0 false fires on the sorted twin for both. CRAMs `moved` and `high_early` (own index): A7 fired on 12 of 12 and 128 of 128 missed fetches, (d) on 0 |
| Records sharing the verdict map's key, local arms | patient arms 0 groups; HG002 arms 1,212-4,839 groups of exact copies; copies that differ in a field the call reads: 0 |
| F2 on develop (made-up BAM; one ALT read and its copy with quality 5 at the ALT base) | AD 13 at `GBCMS_JUDGE_BUDGET_MB=0`, AD 14 at 128 MB |
| The judge's scratch pools (review: garbage written into every reused array before each programme) | 571 of 571 library tests pass in two modes; a late-garbage control fails (the test is live) |
| M7 (HPC, job 11643184): the census on 29 production BAMs (33 lines: 10 IMPACT and 9 ACCESS from pf73, with their rows; pf76's 10 FORTE) | 29 of 29 `SO:coordinate`, an index no older than the file, **the first 10,000 records** in order (the rest of each file was not read). The 19 DNA BAMs (23 row sets, records starting within 600 bases of a row): every line read records (kept share 0.75-0.82 IMPACT, 0.97-1.00 ACCESS); 0 records share the verdict map's key. The census keys the raw record; the engine keys it after `clip_to_fragment` (`engine.rs:1246-1249`) |
| M8 (local): develop (`s3a`) at `GBCMS_JUDGE_BUDGET_MB` 0 and unlimited against 128 MB on the gate's 7 judge arms | 0 differences at 0 MB and at unlimited: all 7 arms, 1,693 runs each, every field, and the 8 whole logs. each run's wall seconds, summed over the 7 arms (local, 4 at a time; not a speed measure; the gate prints them as "CPU-seconds", but `batch680.py` times each run by the wall clock): 10,447 at 0 MB, 9,529 at 128 MB, 9,535 unlimited (the rescue arm 1,458, 1,092, 1,044) |
| The caches outside the judge (Opus audit, `scratchpad/speed2/caches/audit.md`; 24 caches) | 23 pure; **1 impure: the spliced cache** (`carrier.rs:192-198`, used at `1542-1609`), RNA only. Its key (position, REF, ALT, splice segments) leaves out the caller's layout (masks, background, other alleles, read direction), and one cache per row (`engine.rs:1287`) serves both the row's rules and the decomposed twin's rules (`engine.rs:1385-1390`, which bring their own guard). Probe (rerun 2026-11-17): the twin's read is ALT with a fresh cache and neither once a co-listed sibling with the twin's alleles filled it under the row's rules; the reverse order flips the sibling from neither to ALT. No budget decides it: the call order does. Run at the read-call level; the engine path is traced in code, not run end to end |
| M9 (HPC, job 11694480, 2026-11-17, 1 h 2 min): the M7 BAMs in whole | all 29 production BAMs pass the whole-file order pass (htslib's own rule through `samtools index -o /dev/null`; nothing written); over the 33 row sets, 124,813 fetches (IMPACT 54,450, ACCESS 26,392, FORTE 43,971): check (d) fired 0 times, A7 0 times, narrow and wide fetches equal. Writers by @PG: IMPACT Picard MarkDuplicates then GATK (htsjdk), ACCESS bwa and ABRA2, FORTE STAR: the whole-file pass covers the htsjdk-written IMPACT files that §7's proof does not |
| M10 (local): A1 and A7, prototype on S5 (`a7.patch`, sha256 7af7947d; frozen `src_a7`; `GBCMS_ORDER_CHECK` = `a7` (default), `a1` or `off`, measurement only) | 597 Rust tests pass, clippy clean. Per file (60 BAMs, 20 CRAMs and the probe files all have fewer than 10,000 records, so (c) stops every one at open). Per fetch, as if the disorder lay past record 10,000: whole-bin fetches, A1 stops 51 of 60 BAMs, A7 59 (fetches that missed: A1 0 of 223, A7 182); per-row regions, A1 37 of 60, A7 60 (A1 0 of 168, A7 153); 20 CRAMs: both stop 20 (A1 0 of 80, A7 80). A7 leaves fetches short in 14 of the 60: the moved record's new start sits in a later 16 kb index window than the record before it, so the stale index starts the fetch past it. The shuffled CRAM with the `.crai` its failed index left: only (c) stops it. False fires on sorted files: 0 for (c), A1 and A7 (12 random files, 1,949 fetches, 37,576 records; the twins; the whole S5 suite run under A7). Cost on a made-up file (one 248 Mb contig, 40,000 rows, 28,761 fetches, 1 thread): A7 reads 1.87 M records past region ends against 139 k counted, +0.5 to 0.8 s user time over A1 and off (3.4-3.9 s); (c) 2-4 ms per count call. The gate's 18 arms (2026-11-17, against S5, beside a control run of S5 under the same load): **A7 passes**, 0 differences on all 18 arms, every field and the whole logs; **A1 passes** once its RNA fill-out log arm is run alone (side by side, three gates rewrote one shared editing-site file, so A1's run loaded it twice: a harness race, fixed in `batch680.py` by writing the file only when its content changes). CPU time over all arms 1.002 of S5 for both (tier 1.014 A7, 1.011 A1; WES 1.011, 1.009; HG002 0.950, 0.943; the 1.3-1.5 on the `logs` and `multi` arms are runs of 5-7 CPU-seconds); peak memory per run median 1.001, at most 1.24. The speed measure is pf77 on HPC |
| M11 (local, 2026-11-17): the F2-a build (`f2a_v2.patch`, sha256 0600dd4e; the review's removal on clean develop) | **gate passed**: 0 differences on all 7 judge arms (1,693 runs, every field) and in the 8 whole logs, against `s3a`. Beside a control run of `s3a` under the same load (`GBCMS_GATE_RSS=1`): CPU time 10,725 s against 10,785 s (0.994); peak memory per run, median ratio 0.995-1.011 by arm, at most 1.13 (the log arm's small runs, 302 against 267 MB); the largest peaks fall (1,267 against 1,432 MB; 1,511 against 1,614 MB). The HG002 row drawn out (2026-12-01, on develop 03b4376e against `f2b`, the fix's frozen build): chr2:50206884 AC>- of the short-deletion arm, whose 52 reads hold 20 pairs of exact copies (the arm's 2 rows with any copies; the most). RD 16, AD 26, DP 52, fragments 11, 15 and 30, and the MAF row byte for byte, before and after; `--trace` writes 64 judge lines where it wrote 40 |

## 4. Options

### 4.1 A: the sort-order contract

| Option | What it does | Valid input | Broken input | Cost |
|:--|:--|:--|:--|:--|
| **A1: two record checks, each stops the sample with a clear error** | (c) prefix: the first 10,000 records follow htslib's own index rule (one block per contig, starts never fall within a contig, unplaced last); (d) per fetch: starts never fall among the records one fetch returns (dropped records included). (d) replaces S5's fallback | no change (§7) | stops where (c) or (d) sees disorder; the message names the contig and two positions and says "sort it (samtools sort) and index it again". (d) never sees the records its own fetch missed (§3): it fires only when another fetch returns the moved record | one more open and 10,000 records per count call; one compare per record. (c) on CRAM untimed |
| **A7: A1 plus the wide read** | each fetch reads from the region's start to the contig's end with the same public calls (`fetch`, `records()`, `engine.rs:1188`), stops by itself at the first start at or past the region's end, and reads 64 records more; (d) also checks those 64 | no change: the counted records are the same (probe: equal records on the sorted twin; 0 false fires in 216 fetches) | fires on most fetches that missed records (M10: 182 of 223 whole-bin, 153 of 168 per-row, 80 of 80 CRAM); stops 59 of 60 BAMs by bins, 60 of 60 by regions | 65 records past each region's end (M10's made-up file: 1.87 M extra against 139 k counted, +0.5-0.8 s); the gate's arms in M10. No `unsafe` and no chunk list |
| A2: A1 plus an opt-in full order scan | reads the whole file once before counting | off by default: no change | proves order | one full read of each file (M10); a new option (the operator has preferred no new flags) |
| A5: read each fetch's chunks to their end (no early stop, as noodles does) | sees all disorder inside the chunks the index names | no change | closes the case of a file with its own index (an unsorted CRAM) | up to one 16 kb index bin of extra records per fetch; needs htslib's chunk list (low-level or `unsafe`); A7 is its public-API form; a later prototype |
| A6: an index offset check (BAM only) | per contig, the start offset of the index's first chunk lands on a record of that contig | passes only with start offsets read from the index htslib loaded (review: end offsets and an own parser refuse every valid file) | catches an index from another file | 0.35-1.9 s on 3,366 contigs (local); `unsafe` FFI; a later prototype |
| A8: `.crai` slice starts in order per contig (CRAM only) | reads the CRAM index only | no change | sees a low record moved late, not a high record moved early | index-only, cheap; not measured; a later option |
| A3, A4, the header check | refuse non-`coordinate` SO, an older index, or `SO:queryname` | each refuses valid files (§3) | — | rejected |
| A0: keep S5's fallback | re-reads a bin whole on disorder seen in one region | — | matches develop's wrong counts; repeats `--trace` lines | rejected |

**(c)'s rule on errors and short files.** (c) stops checking at the first read error, at the file's end,
or after 10,000 records. It raises only the order error. A read error is left to the read path that
meets it today, so every error stays identical (a truncated block that no bin fetches still gives no
error). A file with fewer than 10,000 records, or with unplaced records only, is checked as far as it
goes. The switch that turns the checks off in tests is a `cfg(test)` Rust item, not a PyO3 parameter, so
`src/gbcms/_rs.pyi` does not change. gbcms's own errors stay identical; on a truncated BAM, (c) adds
htslib's own stderr lines (two `[E::bgzf_read...]` lines and one more "EOF marker is absent" warning;
M10's smoke run: exit 0, the same counts).

**A7's rule on errors.** htslib keeps a BGZF read error on the reader (`bgzf.c:998`), so a look-ahead
that reads into a damaged block would fail every later fetch on that worker. The prototype reopens the
reader: after an unreadable record before the region's end, the region's own fetch reads on from the
records already handed on; an unreadable record past the region's end only ends the look-ahead. The
truncated-BAM test fails without the reopen and passes with it.

**A1 and A7 detect disorder; neither proves order.** Only a full pass (A2) proves it. After A7, a broken
file is refused, or is still counted wrongly with no word where a low-start record moved late by more
than 64 records, or where the record sits in chunks a stale index does not name (M10: 14 of 60 files
leave some fetches short; other fetches still stop 59 of 60 by bins, 60 of 60 by regions). Under A1 by
regions, S5's two waiting tests stay silent (DP 0 and DP 2): each region's own fetch stops at the moved
record.

**Worked example (S5's review construction).** A sorted BAM with two SNV rows 5,000 bases apart in one
bin; one read of row A swaps its start with the first read of row B; the index from the sorted copy is
kept. Develop counts row A: DP 7, RD 3, AD 4; S5 by regions: DP 0, silently. With A1, a fetch that
returns the moved record stops the sample, and a file this small (fewer than 10,000 records) stops at
open by (c). Past record 10,000, per fetch (M10): by S5's regions, A1 stops 37 of 60 and A7 60 of 60.

### 4.2 B: the verdict cache and the budget

| Option | What changes | Cost | Exact |
|:--|:--|:--|:--|
| **F2-a (recommended): remove the verdict map** | the copy in F2's corner gets its own call (develop's value at budget 0); exact copies get the same call through the judged map (keyed on the whole read view); `--trace` prints the per-read judge lines once per copy (HG002 arms: 1,212-4,839 more groups); the `GBCMS_JUDGE_CACHE_TRACE` line loses its verdict-map count; the other caches get the map's room | saves per judged read the key's build and hash; frees about 253-313 bytes per entry (64 + 48 + 1 B plus the key's heap of 140-200 B for 150-250 bp reads); time and peak memory measured in M11 | yes |
| F2-b: complete the key | add qualities, MAPQ, AS/XS/NM/YO, TLEN, mate contig | +150-300 bytes per entry; kept complete by hand | yes, while complete |
| F2-c: key by record identity | the record's address | never hits in DNA | yes |

**Worked example (F2).** Two copies of one read reach an SNV row's call: same name, flags, position,
CIGAR and bases; the copy has base quality 5 at the ALT base (below `--min-baseq` 20). Today: with room,
the copy takes the first copy's call (ALT), AD 14; without room, its own (depth only), AD 13. After F2-a:
AD 13 at every budget. No such pair is in the 16 local arms or the 19 production DNA BAMs (§3). M11
adds one real HG002 row with exact copies, before and after.

**RNA (#333, 6.9.0).** The judge refuses RNA today (`engine.rs:444`), and 6.8.0 keeps RNA on the rules
path (operator, 2026-11-12, D3-B in `420-cycle-order.md`). So F2-a is DNA only in 6.8.0. When #333 lets
the judge read RNA, the per-transcript counts and ASJD call each record again in the same row (the
comment at `decide.rs:1313-1314` says they reuse the main counts' call); with no verdict map that is up to
3 calls per record per row. #333 then needs a pure reuse: a key on the record's identity, its qualities
and the read rules (F2-c with the rules in its key), measured on FORTE.

**The caches outside the judge.** The class fix covers every cache. The audit (Opus, 2026-11-17,
`scratchpad/speed2/caches/audit.md`) read 24 caches, 11 outside the judge and 13 inside it: 23 are pure,
each with its reason (among them the guard's whole-read haplotypes, `carrier.rs:2332-2354`; `Tolerance`,
`carrier.rs:655-701`, which inherits the spliced cache's fault through the windows it reads;
`CachedFasta`, `normalize/fasta.rs:10-51`; the GTF and editing-site memos); every cache whose admission a
budget decides is pure; the spliced cache is not (below, D9).

**The spliced cache (RNA rules path, in 6.8.0).** The audit's one impure cache is on the path RNA
uses in 6.8.0, so the class fix must cover it in this release. Options: **S-a (recommended): key the cache
on everything its windows read** (the layout's masks, background, other alleles, `from_right`,
`cut_left`, and the raw junction ends `own_edge` reads, `carrier.rs:1589`), exact for every caller; S-b:
give the decomposed twin its own cache in `decomp_rules` (fixes the case found, not the class); S-c: no
cache (time measured on the RNA arms). Measure first: the S-a build on the gate's RNA arms (the RNA tier's
33 runs, the RNA fill-out, the FORTE arms) and on the 10 FORTE BAMs, every field; a count change is the
decision protocol's case (register entry, worked example).

**The budget after F2-a.** Every cache is then pure (the review found no state that survives a read and
changes a call), so the budget's choice of entries changes time and memory only. Options: **D0
(recommended), keep today's 128 MB rule** (M8: unlimited room takes the same summed wall time as 128 MB, no room 9.6%
more); D2, charge sizes computed from the inputs (the same choices under every scorer, but needs an
upper-bound proof per entry); D1, count caches only (peak memory can rise; measure HG002 SV). The 128 MB
knee (`mod.rs:95-98`) was measured with the verdict map charged; M11 measures it without.

## 5. Effects map

| Place | A1 or A7 on valid input | A1 or A7 on a broken file | F2-a |
|:--|:--|:--|:--|
| MAF, VCF, mFSD, observation Parquet, every field | unchanged | the sample has no output where a check fires; else wrong as today | unchanged except F2's corner (RD/AD and strands, fragment counts and VAF where the copy decides its fragment, `partial_alt`, the flags read from them, the observation rows and mFSD class of that fragment) |
| `--verbose` log | unchanged | one ERROR line through the sample's failure; S5's per-bin DEBUG line of the failing bin and the per-BAM SEQ/QUAL warnings are not printed | unchanged |
| `--trace`, `GBCMS_JUDGE_CACHE_TRACE` | unchanged | the fallback's repeated lines are gone | judge lines once per exact copy; the cache line loses a count |
| Errors | none new; a read error stays where it is today ((c)'s rule, §4.1) | new: the order error, in Phase 0 of a bin or at open; with several threads, which bin reports first can differ between runs | none |
| `--rescue-mnp` recount | unchanged: its own count call opens the file and fetches other rows' bins, so (c) runs again and (d) checks those fetches too | (d) or A7 can fire in the recount after the main count passed; the sample then fails as a whole | unchanged |
| Tract-cluster claiming | unchanged: it claims from the same records | the order error stops the sample before any claim | unchanged |
| `gbcms merge` | unchanged | a part whose sample failed has no output to merge; what merge does then is traced in A's build before code | unchanged |
| CLI and Nextflow | unchanged | the sample fails, other samples go on, exit 1; Nextflow's `errorStrategy` is `finish` for exit 1 (`nextflow/nextflow.config:128`), so one refused BAM ends the run after the running tasks finish (D8) | unchanged |
| Data types | DNA, RNA, BAM, CRAM, fill-out (many BAMs per call: the open-time cost per BAM): one check path for all | the same | DNA only in 6.8.0 (§4.2, RNA) |
| Time, memory | +1 open and 10,000 records per count call (twice with `--rescue-mnp`); one compare per record; A7: up to 64 records per fetch region (M10) | — | a little less time per judged read; more room for the pure caches; M11 |
| Tests | the new tests in §7 | the same | two existing tests change (D6); the new tests in §7 |
| Docs | "coordinate-sorted and indexed; gbcms detects disorder it reads but cannot prove order" in `docs/reference/input-formats.md:160-161` (D5's home: it already says "Coordinate-sorted"), `docs/getting-started/index.md`, `docs/cli/dna.md`, `docs/cli/rna.md`, `docs/reference/molecule-observations.md`; the order error in `docs/resources/troubleshooting.md` (beside `:59`); the `bai` column must index this file (`docs/nextflow/samplesheet.md:20`); S5's lines; the CHANGELOG | — | the register entry (`docs/reference/read-judgment.md`); `.agents/rules/architecture.md:59` (the per-row verdict caches); the cache trace line in `docs/proposals/sequence-judge.md`; the CHANGELOG |

## 6. What this cannot see

- A: with A7, a low-start record moved late by more than 64 records, and a record in chunks a stale index
  does not name; with A1 alone, every fetch that missed records (§3) unless another fetch returns the
  moved record; a CRAM's moved record past the first 10,000 records unless a fetch returns it. M7 read
  only the first 10,000 records of each production BAM; M9 reads them in whole.
- A with W2 (§12; D10 chose it, at one step of 16 Mb): its reads are a subsequence of A7's. In a file whose own index
  matches its disorder (htslib cannot write one), a chunk of a bin past the window that lies early in the
  file is in A7's query and not in W2's, so A7 can stop a fetch that W2 does not; that fetch misses no
  record. On a disordered file that no check stops, W2 can hand on fewer records than A7 (review 3: 56 of
  400 fetches at a 4 kb window, 0 at 64 kb and 1 Mb).
- B: F2's corner in BAMs we have not counted (M7 found 0 in 19 production DNA BAMs, keyed on raw records;
  HG002's copies are exact); RNA, which the judge does not read in 6.8.0; time and memory until M11.

## 7. Proof and tests

- **A on valid input.** htslib reads a fetch's chunks forward in file order and returns one contig's
  records (`hts.c:3415-3428`, `4101-4152`, `4141-4143`; CRAM `cram_decode.c:3480-3497`). A sorted file
  holds each contig's records in one block with starts that never fall, so (c), (d) and A7 never fire.
  (c) is htslib's own index rule (`hts.c:2482-2497`), which every BAM that htslib indexed meets; an index
  made by another tool (htsjdk) carries no such proof, which M9's whole-file pass covers. The engine's
  htslib is 1.19.1 (rust-htslib); the probes used 1.21 (pysam) and 1.23 (samtools).
- **B on valid input.** `classify` is the verdict map's only reader; the judge's other caches are pure
  (§4.2), and the caches outside the judge are read before D6; so removing the map changes a call only in
  F2's corner.
- **Tests (A):** random sorted BAMs and CRAMs: no check fires, and the counts equal the counts without the
  checks; S5's layout with the sorted twin's index stops, by regions and whole; the review's probe layout
  (two starts swapped) stops under A7 on the fetch that missed; an unsorted CRAM with its own `.crai`
  stops where the moved record is within the first 10,000 or in a fetch; a shuffled CRAM with the `.crai`
  a failed `samtools index` left; the prefix rule (contig blocks, ties, unplaced last); (c) on a truncated
  BAM and on a BAM with fewer than 10,000 records: today's error and today's counts; `SO:queryname` with
  records in order counts as today; S5's two waiting tests and its fallback test rewritten to expect the
  error (S5's own new tests). The repo has no CRAM counting test today: these are the first.
- **S5's tests that A changes** (uncommitted, S5's own; the operator hears before they land): the fallback
  test becomes `a_bin_whose_regions_give_records_out_of_order_stops_with_the_order_error` (it asserted the
  bin is read whole; it asserts the order error under A1 and A7, by regions and whole); the two waiting
  tests are un-ignored and assert the error under A7, by whole bins under A1 and from (c), and silence
  under A1 by regions (DP 0 and DP 2, as S5 counts today); two helpers change signatures only.
- **Tests (CLI):** a refused sample on the model of `tests/test_hi1_exit_codes.py`: the failed sample, no
  MAF, the observation Parquet discarded, exit 1, the other samples' outputs intact; the four count
  relations on every count that is written.
- **Tests (B):** the F2 case gives AD 13 at 0 MB and 128 MB, at `--min-baseq` 0, 10, 20 and 30, as a Rust
  in-module test (the budget override `BUDGET_FOR_TESTS` is `cfg(test)`, and the env var is read once per
  process, `mod.rs:106-119`); the review's garbage-in-the-pools test kept as a repo test; the gate's judge
  arms at 0 MB, 128 MB and unlimited with identical outputs (M8). F2-a rewrites the comments at
  `decide.rs:1313-1314` and `decide.rs:1608-1609` and drops the import it leaves unused (`mod.rs:29`).
- **Contract tests to keep:** every counting test (the four count relations); `tests/test_binning_invariance.py`;
  S5's oracles and property test; the judge's budget tests (`mod.rs:2181-2234`).
- **The gate (each fix its own build):** the 18 arms against develop, every field and the four whole
  logs: 0 differences on valid input.

## 8. Decisions for the operator

- **D5 (A), after M9 and M10:** A1, or A7 (A1 plus the wide read), with the stated limit: each detects
  disorder it reads and does not prove order. The choice rests on A7's cost against S5's gain (M10) and on
  M9 (no check fires on a production BAM). A5, A6 and A8 stay later options; A2 only if you want an opt-in
  full scan. No header check.
- **D6 (B), after M11 and the read of the caches outside the judge:** F2-a, with a register entry. It
  removes the existing test `a_records_key_is_develops_in_its_bytes_and_its_capacity` (`decide.rs:1968`:
  the verdict map's key has develop's bytes and capacity; the key no longer exists) and changes
  `a_call_takes_the_view_its_site_was_read_from_and_only_that_one` (`mod.rs:2338`: it calls `drop_view`,
  which goes with the map; the dropped-view branch and its `dropped > 500` check go, every other assertion
  stays). Evidence: the real removal (review 2, `review_source2/tree_f2a`): only these two tests change,
  570 library tests pass, the F2 case gives AD 13 at every budget. DNA only in 6.8.0; #333 inherits the
  RNA reuse rule (§4.2).
- **D7 (B, the rule for S3b):** after F2-a, a speed change may change which entries the budget admits, as
  long as every output, `--verbose` line and error stays identical; time and peak memory are measured
  (peak within 2 times `fin473`). D0 keeps 128 MB. Evidence: M8 (0 MB, 128 MB and unlimited identical on
  1,693 runs each); the judge writes every DEBUG and WARN line in the site's build, never on the per-read
  path a cache hit skips (review 2).
- **D9 (B, the spliced cache; RNA, in 6.8.0), after its measurement:** S-a, the key holds every input
  the windows read; a register entry if any RNA count changes.
- **D8 (A, Nextflow):** one refused BAM ends a Nextflow run (exit 1, `errorStrategy` `finish`).
  Recommended: keep today's rule; the error names the file, and a broken input set should stop the run.
  The other option: finish the other samples, then fail (a new exit code and a config change).

- **D10 (A, the wide read's cost; 2026-12-10), after review 3 of §12:** W2, the wide read in steps: to
  1 Mb past the bin end, then 16 Mb, then the contig end, each next step only where the one before holds
  fewer than 65 records past the bin end (recommended; §12.5); or keep A7 as it is and accept its cost.
  R (read on from where htslib stopped) is not offered: it stops less than A7 (§12.4) and needs unsafe
  calls.
- **D10 is W2 in steps; build it and measure it (decided 2026-12-10).** The build's first
  measurement (§12.8) puts the steps (1 Mb, 16 Mb) back to the operator.
- **The steps are chosen on the HPC production cells, not on the local arms (§12.7) (decided 2026-12-10).**
- **W2 has one step of 16 Mb, then the contig's end (`WIDE_STEPS = &[1 << 24]`), on pf95 and pf96 (§12.9)
  (decided 2026-12-10).** Its rules-path cells over 1.03 of develop's CPU are accepted:
  IMPACT 1,000 rows x 1 BAM (1.069 over 9 repeats), IMPACT 20,000 x 1 (1.029) and ACCESS 5,000 x 9 (1.032). R
  (read on in the file) stays not offered: it stops less than A7 (§12.4).

- **Decided (operator, 2026-11-18: "Yes, both"):** D5, A7 (A1 plus the wide read); D6, F2-a with its register entry, and
  the operator's OK to remove `a_records_key_is_develops_in_its_bytes_and_its_capacity` and to drop the `drop_view` part of
  `a_call_takes_the_view_its_site_was_read_from_and_only_that_one`; D7, outputs fixed while the entries the budget holds may
  vary, D0 at 128 MB; D8, keep today's rule (a refused BAM ends a Nextflow run; the error names the file); D9, S-a (the
  spliced cache keyed on every input its windows read).

## 9. Order of work, and models

1. M9 (HPC, under the standing scope; counts only), M10 and M11 (local); the read of the caches outside
   the judge (Opus); then D5, D6 and D8 come to you with the numbers (D7 can be decided now).
2. A on its own branch from develop (Opus writes, Fable reviews the diff, Sonnet gates); S5 rebased on it,
   its fallback replaced by (d) (and A7 if D5 chooses it).
3. B (F2-a, D0) on its own branch with its register entry (the same roles); then D7; then S3b in the read
   call.
4. pf77 times A, B, S2, S3a and S5 on HPC.

## 10. State

- 2026-11-17: research (survey, code, local census); revision 1; review (Fable, 7 findings); revision 2.
  S5's gate passed. M7 submitted (job 11643184).
- 2026-11-17: M7 reported (29 production BAMs sorted and in order in their first 10,000 records; 0 F2
  pairs in the 19 DNA BAMs). M8 reported (0 differences at 0 MB and unlimited).
- 2026-11-17: review 2 (Fable, 8 findings; verdict revise). The operator accepted every proposed fix
  ("Accept all defaults"); revision 3. D5 and D6 now wait for M9, M10 and M11; D8 is new.
- 2026-11-17: M9, M10 and M11 reported (all clean: §3). D5, D6, D7, D8 and D9 have their measurements.
- 2026-11-17: M9 submitted (job 11694480); M10 (Opus) and M11 running. The cache audit (Opus) found the
  spliced cache impure (RNA rules path): D9 is new.
- 2026-12-01: B (F2-a) built on its own branch `fix/335-verdict-map` from develop 03b4376e (worktree
  `.claude/worktrees/335-f2a`), after RJ-36 (#447): `f2a_v2.patch` applied, its one hunk that RJ-36 moved
  placed by hand; the comments at the call (`decide.rs`, the per-transcript reuse) and in the budget test
  rewritten; the unused import dropped. The two existing tests change as D6 named them (one removed, one loses
  its `drop_view` part). New tests (§7, tests for B): the F2 case at the call (4 pairs of copies that differ in
  the ALT base's quality, XS or MAPQ: the second copy's call is its call alone at no limit, 0 bytes and 128 MB)
  and at the row (AD 13 at every budget at `--min-baseq` 10, 20 and 30, AD 14 at 0), both failing on develop;
  the garbage test (garbage in every reused array of the judge's workspaces and kept values at the start of
  each programme: every verdict and site on 40 random sites unchanged; a control that writes the garbage after
  the programme fails, so the test is live). 579 Rust tests pass, clippy clean. The gate against develop
  03b4376e (build `f2b`, the patch frozen on clean develop; all 18 arms, 3,521 runs): **0 differences** in
  every field and every whole log. Time and peak memory beside a control run of develop under the same load
  (`GBCMS_GATE_RSS=1`, `perf/f2a/rss_compare.py`): CPU time 11,882 s against 12,200 s (0.974); runs of 5
  CPU-seconds or more, median ratio 0.955, at most 1.095; peak memory per run, median ratio 0.995, at most
  1.41 (a 152 MB run at 214 MB); the largest peak 1,771 against 1,811 MB. The rules arm, where the judge does
  not run, shows the same spread (CPU 0.911; peak memory 0.68-1.24 per run), so these differences are the
  noise of two lanes on one machine: no change in time or memory is measured.
  The HG002 row: §3, M11. No push and no PR until the work is sure.
- 2026-12-10: D5 stays A7 (decided 2026-12-10). A7 built on `fix/335-order-check` from develop
  9cb125bc (worktree `.claude/worktrees/335-a7`), committed locally (b6e402bb) after the whole qa-check.
  The 18-arm gate against develop's release code (build `fi16` against `oa7b`): **0 differences**. Local
  timing: no arm of 5 s or more over 1.03. HPC pf94 (the 8 production cells, both paths, 3 repeats; the
  control `o335fi16` in the same tasks): 0 rows differing in 300 MAF comparisons, every run exit 0 (no check
  fired); the judge path at most 1.025 of develop's CPU; the rules path over 1.03 in 5 of 8 cells (up to
  1.145). The cause and the candidates: §12. D10 is new.
- 2026-12-10: §12 research (the survey of other tools and of htslib's iterator, Fable; the cost and detection
  scripts); revision 1 of §12; review 3 (Fable, 8 findings; verdict revise: W2 gains nothing on isolated sites
  of a sparse contig, R stops less than A7, the fallback's condition and error rules, the tests); revision 2
  (W2 in steps of 1 Mb and 16 Mb; R not offered; §6 and §12.6 effects). D10 waits for the operator.
- 2026-12-10: W2 built in `order.rs` at steps of 1 Mb and 16 Mb, committed locally (32eef659) after the whole
  qa-check (§12.8). Two frozen builds, `w2a` (1 Mb, 16 Mb) and `w2b` (16 Mb): the 18-arm gate against develop's
  release code `fi16`, **0 differences** for each; local timing, 220 MAFs identical. HPC pf95 (the 8 production
  cells, both paths, 3 repeats; develop, A7, `w2a` and `w2b` in the same tasks): 0 rows differing in 450 MAF
  comparisons, every run exit 0. pf96 (16 Mb's three cells over 1.03, 6 more repeats). §12.9. D10's steps
  decided: one step of 16 Mb; `WIDE_STEPS` set to `&[1 << 24]`.

## 11. Cost log

- Research: survey (Fable) 0.21 M tokens; code (Opus) 0.39 M; S3b design (Opus) 0.36 M; review of
  revision 1 (Fable) 0.25 M; review of revision 2 (Fable) 0.28 M. HPC: M7 (1 job, 18 min). Local: M8
  (two gate runs of the 7 judge arms, about 95 min each).
- §12 (2026-12-10): survey (Fable) 0.18 M tokens; review 3 (Fable) 0.20 M. HPC: pf94 (6 jobs and 24 array
  tasks; the longest task 18 min); one read of its logs. Local: the synthetic scripts, a few minutes each.
- §12.8-12.9 (2026-12-10): HPC: pf95 (2 builds, 24 array tasks, the longest 23.5 min; a gather and two MAF
  comparisons); pf96 (18 array tasks of under 1 min and a gather). Local: two frozen builds, timing of both
  (about 2 h), two 18-arm gates (about 3 h).

## 12. The wide read's cost on production BAMs (2026-12-10)

### 12.1 What pf94 showed
A7's extra CPU over develop, median of 3 repeats (HPC pf94; the control `o335fi16` in the same tasks shows no
change, at most 1.023):

| cell | rules path | judge path |
|:--|--:|--:|
| IMPACT 20,000 rows x 1 BAM | 1.145 (+5.4 s) | 1.007 (+3.0 s) |
| IMPACT 5,000 x 10 | 1.072 (+17.5 s) | 1.013 (+14.5 s) |
| ACCESS 20,000 x 1 | 1.056 (+1.5 s) | 1.006 (+4.0 s) |
| ACCESS 5,000 x 9 | 1.039 (+3.4 s) | 1.005 (+5.0 s) |

The same seconds land on both paths. The judge path hides them only while it is slow: when #335 brings it near
the rules path's time, they are 5-12% of it (an estimate). The local arms did not show the cost: their BAMs are
slices (§12.7).

### 12.2 The cause: the index query to the contig end
The wide read asks htslib for `[bin start, contig end)`. `hts_itr_query` then collects, sorts and merges the
index chunks of every bin from the bin start to the contig end (`hts.c`, htslib 1.19.1, the version that
hts-sys 2.2.1 bundles), on every fetch, before it reads one record. A production BAM has off-target reads along
every contig, so its index has bins along the whole contig.
- A synthetic BAM with one 249 Mb contig, a read every 1 kb and 2,000 sites of 200 reads
  (`harness/plan670/perf/a7/cost/fetch_cost.py`, public): A7 adds 203 us per fetch to develop's 56 us. The
  query alone adds 178 us (88%); the 64-record look-ahead adds 18 us (9%). Review 3 measured the query at
  +176 us of +199.
- The query cost follows the contig length left after the bin: 275 us with 248 Mb left, 2.4 us with 2 Mb left.
- HPC: fetches = bins x BAMs (the engine's own bin count in the pf94 logs: IMPACT 891, 3,407 and 8,667 bins for
  1,000, 5,000 and 20,000 rows; ACCESS 678, 1,984 and 3,333). A7's extra CPU is 190-620 us per fetch on the
  rules path and 350-430 us on the judge path: the size the query gives on slower cores and real indexes.
- Not the cause (review 3): check (c) runs once per sample; check (d) is one compare per record; CSI indexes
  take the same path; the reopen runs only after a read error.

### 12.3 The candidates
Each hands on the same records as the region's own fetch on a sorted file, so no count changes. A7 checks 65
records past the bin end: the first one (where the region's own fetch stops) and 64 more.
- **W1, a fixed bound:** fetch `[bin start, bin end + W)`; the look-ahead ends at `bin end + W`.
- **W2, a bound in steps, then A7:** W1 at 1 Mb. Where that read ends with fewer than 65 records past the bin
  end (`past <= LOOK_AHEAD`) and before the contig end, the read again to 16 Mb, then to the contig end, each as
  a check only (it hands on nothing). Each step's reads are a subsequence of the next step's (the same first
  file offset, a subset of the chunks, an earlier end; review 3).
- **R, read on:** the region's own fetch, then 64 records read on in the file with no index query, from the
  record where htslib's iterator stopped (left in the caller's record buffer; `hts_itr_next`). Needs
  `sam_read1` on the reader's `htsFile` (unsafe); BAM only (a CRAM decoder stops at its range end).

### 12.4 Measurements (public synthetic data, this Mac; pysam's htslib 1.21)
Cost, extra us per fetch over develop's 56 us (`cand_cost.py`; fetches in random order):

| candidate | a read every 1 kb, 2,000 sites | every 10 kb, 2,000 sites | every 30 kb, 100 sites |
|:--|--:|--:|--:|
| A7 | +212 | +343 | +201 |
| W1, 16 kb | +10 | +7 | +4 |
| W1, 1 Mb | +24 | +23 | +16 |
| W2, 1 Mb then the contig end | +25 | +23 | +190 (71 of 100 fetches fall back) |
| **W2, 1 Mb, 16 Mb, then the contig end** | **+24** | **+24** | **+81** (71 fall back to 16 Mb, none further) |
| R (without the stop record) | +16 | +15 | +16 |

W2 gains nothing over A7 where few records lie within the first window (isolated sites on a sparse contig);
the 16 Mb step keeps the gain to about 60%.

Detection (`cand_reach.py`, fixed seeds; the engine tests' method: sorted reads in uncompressed blocks, two
starts swapped, the file read through its sorted twin's index; one 3 Mb contig; 150 files and 1,200 bin
fetches per layout). The number is the fetches that miss records and are stopped:

| candidate | 1 kb, near swap | 1 kb, far swap | 20 kb, near swap | 20 kb, far swap |
|:--|--:|--:|--:|--:|
| check (d) alone | 157 | 12 | 7 | 11 |
| A7 | 730 | 616 | 613 | 591 |
| W1, 64 kb | 730 | 73 | 87 | 89 |
| W1, 1 Mb | 730 | 404 | 613 | 421 |
| W2, every form | **730** | **616** | **613** | **591** |
| R without the stop record | 564 | 62 | 66 | 53 |

Review 3 ran six kinds of disorder (near and far swaps, one record moved late, one moved early, a shuffled
window, four swaps) at four densities, with 30% spliced records (gaps up to 300 kb) and a third of bin ends on a
16 kb index boundary, windows 4 kb, 64 kb and 1 Mb, 9,600 fetches per run, twice: A7 stopped and W2 did not, 0;
W2 stopped and A7 did not, 0. On the sorted twins W2 handed on the region's own records in order, with no stop.

R is weaker than A7 even with the stop record (review 3, an exact emulation from the file position): in the
20 kb layout, 56 of 400 fetches that A7 stops (29 of them miss records) with a shuffled window, 72 (42) with four
swaps. The iterator's "no more chunks" end comes from its `max_off` clip, which a stale index places in the
sorted twin's layout, so a record moved late lies past it. R is not offered.

### 12.5 Recommendation: W2 in steps (1 Mb, 16 Mb, the contig end)
The steps were changed to one step of 16 Mb on the HPC results (§12.9); the rest of this section holds.
- Detection equal to A7's in every layout measured (here and in review 3).
- rust-htslib's safe API only; one path for BAM and CRAM (a CRAM's reads under a bounded range are a prefix of
  its reads to the contig end: `cram_decode.c`, review 3; not run).
- Cost about +24 us per fetch where the first window holds 65 records; about +81 us on isolated sites of a very
  sparse contig. On HPC about 1-1.5% at most in the pf94 cells if few fetches fall back; the fallback rate on
  real BAMs is not known. pf95 (the job kind of pf94) measures it through the time: a fetch that falls back to
  the contig end costs A7's time.
- The fallback's rules (review 3):
  - it hands on nothing, so a record it cannot read means reopen, then Ok (never `read_own` with a skip count);
  - its own fetch failing means Ok;
  - after `UnreadablePast` in the bounded read there is no fallback (A7 stops at the same record);
  - in the bounded read, `UnreadableWithin` and `NoFetch` stay as today;
  - where `bin end + W` reaches the contig end, the read goes to the contig end at once.
- Tests:
  - a test-only window override (as `CHECKS_OFF_FOR_TESTS`), and every A7 test run again at a small window (the
    existing tests' contigs are 100-220 kb, so at 1 Mb they run only "W2 is A7");
  - exactly 64 and 65 records past the bin end; `bin end + W` at the contig end, one below and one above;
  - a truncated block inside the window, and one only the fallback reads;
  - a CRAM longer than the window, sorted, and one with a read moved early and its own `.crai`;
  - a spliced (RNA) layout;
  - a whole-contig BAM where the window holds 65 records and a sparse one where both steps run, the records equal
    with and without the checks;
  - the detection layouts of §12.4 ported to Rust, W2's stops equal to A7's.
- Timing: the local arms; synthetic whole-contig BAMs (records that compress like real ones: the synthetic ones
  take about 6 bytes each, so the look-ahead's inflate cost is understated); HPC pf95 on the 8 production cells.
  RNA and the sparsest BAM kinds (collapsed cfDNA) on whole BAMs are not in the HPC kit: they need the operator.

### 12.6 Known effects
- On a disordered file that no check stops, W2 can hand on fewer records than A7 (§6). No rule covers counts on
  broken files.
- `cand_reach.py`'s first run seeded from Python's string hash, which changes per process; the numbers above are
  from fixed seeds.

### 12.7 A known effect for the harness
The local arms' BAMs are slices around the rows, so their index is small. A cost that grows with the index
(a query that spans a contig) shows only on whole BAMs: HPC production cells or a synthetic whole-contig BAM.

### 12.8 The build's first findings (2026-12-10)
- Built in `order.rs` as a list of steps (`WIDE_STEPS`), with a test-only override. Tests: the A7 tests run
  again at steps of 4 kb and 16 kb (all pass with A7's numbers); the step and contig-end tests (64 and 65
  records past; the first step at, one below and one above the contig's end); and an equivalence test over
  four kinds of disorder at two densities: 1,280 fetches, 429 stopped by the read to the contig's end, each
  stopped at steps of 1 and 4 kb, of 4 and 16 kb, and of 16 kb alone; where none stops, the records handed on
  hold the region's own records and lie among A7's (4 of 3,840 handed on fewer, the §6 effect).
- **A fallback re-reads the whole bin** (it reads from the bin's start). Where bins are deep and reads past
  them sparse, that costs more than A7's query, and A7's query is cheap there (a small index). Extra us per
  fetch (`cand_cost.py`, pysam):

| synthetic BAM | A7 | W2: 1 Mb, 16 Mb, end | W2: 4 Mb, end | W2: 16 Mb, end |
|:--|--:|--:|--:|--:|
| a read every 1 kb, 2,000 sites of 200 | +221 | +21 | +26 | +51 |
| every 10 kb, 2,000 sites of 200 | +353 | +19 | +25 | +49 |
| every 30 kb, 100 sites of 200 | +204 | +84 (71 fall back) | +21 | +35 |
| every 100 kb, 100 sites of 3,000 | +149 | +621 (71) | +193 (14) | +98 (0) |
| every 1 Mb, 30 sites of 3,000 | +31 | +660 (27 of 30) | +410 (15) | +112 (3) |

  W2 at 16 Mb then the contig end is the one shape that is not far worse than A7 in any layout; it costs
  about 30 us more than 1 Mb where reads are dense. htslib's block cache would make a re-read cheap, but it
  copies every block on the normal path; not taken.

### 12.9 HPC pf95 and pf96: the steps decided (2026-12-10)
- pf95: the 8 production cells, both paths, 3 repeats; develop (`dv9cb1`), A7 (`o335oa7b`), W2 at 1 Mb then
  16 Mb (`o335w2a`) and W2 at 16 Mb (`o335w2b`) in the same task, their order rotated by repeat. 0 rows differing
  in 450 MAF comparisons (75 per build and path); every run exit 0, so no check fired.
- Rules path, CPU against develop (the median over the repeats):

| cell | A7 | W2: 1 Mb, 16 Mb, end | W2: 16 Mb, end |
|:--|--:|--:|--:|
| IMPACT 1,000 rows x 1 BAM | 1.121 | 1.041 | 1.091 |
| IMPACT 5,000 x 1 | 1.041 | 0.959 | 1.010 |
| IMPACT 20,000 x 1 | 1.147 | 1.025 | 1.038 |
| IMPACT 5,000 x 10 | 1.080 | 1.020 | 1.024 |
| ACCESS 1,000 x 1 | 1.015 | 0.990 | 1.016 |
| ACCESS 5,000 x 1 | 1.036 | 0.974 | 0.972 |
| ACCESS 20,000 x 1 | 1.012 | 1.026 | 0.990 |
| ACCESS 5,000 x 9 | 1.039 | 1.078 | 1.031 |
| the 8 cells' CPU summed | 1.069 | 1.027 | 1.023 |

- Judge path: all three at 0.960-1.023 of develop's CPU. Peak memory is over 1.10 on ACCESS 5,000 x 9 (judge)
  for all three (1.15-1.23); develop's own repeats there span 2,410-2,794 MB and pf94's control reached 1.056,
  so it does not tell the shapes apart.
- pf96: 16 Mb's three cells over 1.03, 6 more repeats beside develop on the same node. With pf95's 3 repeats:
  IMPACT 1,000 x 1 1.069 (over 1.03 in 7 of 9 repeats; about 0.7 s on a 10 s run, about 0.8 ms per fetch);
  IMPACT 20,000 x 1 1.029 (5 of 9); ACCESS 5,000 x 9 1.032 (the paired median 1.022; 3 of 9).
- Local (frozen builds against develop's release code): the 18-arm gate, 0 differences for each shape; 220
  timed MAFs identical. At 5 s or more, 16 Mb has no arm over 1.03; 1 Mb then 16 Mb has one (the IMPACT
  20,000-row slice, judge path, 1.082).
- Why one step of 16 Mb: the two assays want opposite steps. On IMPACT the cost is the index query, so a smaller
  first step costs less. On ACCESS the cost is the fallback, which reads the deep bin again (1 Mb then 16 Mb:
  1.078 on ACCESS 5,000 x 9, in all 3 repeats), so no fallback costs least. 16 Mb almost never falls back, has
  the lowest sum, and has no local arm over 1.03. On a coordinate-sorted file with its own index every list of steps
  hands on the same records (§12.3), so there the choice changes time only. On a file out of order that no
  check stops, a list can hand on fewer records than the read to the contig's end (§12.6; 4 of 3,840 fetches
  in §12.8). The decision and the accepted cells: §8.

## 13. A failed reopen after a look-ahead read error (decided 2026-12-11: O3, with tests)

Found by the outside review of PR #458 (CodeRabbit, finding on `order.rs:315`). Reviewed once (Fable,
2026-12-11: revise; 8 findings, all taken below). Not a count rule: on a file that gbcms can read, no count
changes under any option. It is the error contract of source fix A.

### 13.1 The class

The wide read (the look-ahead) reads past a bin's end. Where it meets a record that it cannot read (a
damaged or truncated block), htslib keeps a BGZF read error on the reader: `bgzf_read_block` returns -1
while `errcode` is set (`bgzf.c:998`), and a seek does not clear it. So today `read_fetch` opens the file
again, at three places:
- past the bin's end, the bin's own records all read (`Wide::UnreadablePast`, `order.rs:367`);
- in a further step, a check only (`check_further`, `order.rs:386`);
- before the bin's end (`Wide::UnreadableWithin`, `order.rs:369`), then the bin's own fetch reads on. The
  own fetch can end where its index chunks end, before the damage (`order.rs:400-401`), so here too the
  error can be the look-ahead's alone.

`reopen` opens the new reader while the old one still holds its file descriptor (`order.rs:310-319`).
Where that open fails (no free descriptor, the file removed or not reachable, a CRAM reference that cannot
be set), the error goes up through `count_bin_shared` (`engine.rs:1224`) and the sample fails. Develop
counts that bin: its fetch reads the bin only (`origin/develop`, `engine.rs:1188`).

Principle: the look-ahead never gives an error that the region's own fetch does not give. The doc comment
of `read_fetch` (`order.rs:337-345`) already promises this; a failed reopen breaks it.

Scope: the open fails only with no free descriptor or with the file gone. The run opens the file once per
Rayon job already (`map_init` calls `init` once per job, `rayon-1.12.0/src/iter/mod.rs:642`;
`engine.rs:730-745`), so a run short of descriptors is likely to fail at the next job's open on develop too
(where a next job starts; not an equivalence).

CRAM: the source suggests that CRAM keeps no read error. `cram_read_container` sets `fd->err = 0` and
`fd->eof = 0` on each call (`cram_io.c:3796-3797`), and the range seek frees the container and clears `eof`
(`cram_index.c:598-605`). No test reads a truncated CRAM yet. If CRAM keeps no error, its reopen is
needless, and a failed reopen is the only way a CRAM gets the new error.

### 13.2 What already touches it

- Plan §6, "A7's rule on errors" (the reopen came from the prototype; the truncated-BAM test fails without
  it). §12.3: R was not offered, in part because it needs `unsafe` calls. The crate has no `unsafe` block
  today.
- Code: `order.rs` `REOPEN` (`:299`), `reads_on_this_thread`, `reopen`, `read_fetch`, `check_further`;
  `engine.rs` the worker's `init` (`:730-745`) and `count_bin_shared` (`:1164`; its only use of the reader is
  `read_fetch` at `:1224`).
- Tests: `a_truncated_bam_gives_todays_error_and_todays_records_with_the_checks` (`engine.rs:7813`) and its
  small-step twin; its next-fetch check compares only `is_ok()` (`:7853`). No truncated-CRAM test.
- Calls that hold the reader: `read_fetch` once in production (`:1224`) and 10 times in tests; the helpers
  `seen_in` (`:7165`), `fetched_at` (`:7915`) and `own_fetch` (`:7924`); one test reads `bam.header()`
  (`:7863`).
- rust-htslib 1.0.1: `IndexedReader` has no close; only its `Drop` closes the file (`bam/mod.rs:1032`); each
  open loads the index again. hts-sys 2.2.1 has a generated setter for the BGZF error (`BGZF::set_errcode`).
- Harness rule: time a change to the wide read on HPC, not on the local arms alone
  (`measurement-harness.md:176-177`).
- `REJECTED.md`: no entry on the reopen.

### 13.3 Options

- **O1, defer the reopen with a thread-local flag.** A look-ahead-only error marks the reader as failed and
  returns the bin; the next `read_fetch` on that thread opens the file first. The flag belongs to the thread,
  not the reader: a flag set by job A's last bin is still set when job B's `init` gives that thread a fresh
  reader, so B opens the file again for nothing (and can fail there) unless `reads_on_this_thread` clears the
  flag. The open still needs a spare descriptor. The within path keeps its open at once.
- **O2, a reader slot (recommended).** A small type in `order.rs` owns the reader as an `Option`, with the
  file name and the CRAM reference, and replaces `REOPEN`. A look-ahead-only error (past the end, or in a
  further step) drops the reader at once (its descriptor and index are freed) and returns the bin. The next
  fetch that needs a reader opens the file first (`read_fetch` reads the header before the fetch, so the
  slot fills first). In the within path the slot drops, then opens at once (the bin needs it). The
  `count_bin_shared` signature, the worker's `init`, the 10 test calls and the 3 helpers move to the slot.
  Conditions: 1 on every fetch (an empty slot opens the file), 3 on error paths (the drop on a look-ahead
  error, the drop then open in the within path, a new error text at a bin: "Failed to open BAM/CRAM" without
  "BAM init failed"). Peak memory falls on a reopen (the old index is freed before the new one loads). Limit:
  an open by name that fails, in the within path or at the next fetch, fails that bin, where develop counts
  it from its open descriptor.
- **O3, leave as is.** Reply on the PR that a failure needs both a damaged file and a failed open.
- **O4, clear the BGZF error in place (BAM only).** On a look-ahead-only error, clear the reader's `errcode`
  through `htsfile()` and the generated setter; the next fetch's seek resets the block state
  (`bgzf_seek_common`) and `hseek` empties the buffer and clears `at_eof` (`hfile.c:471-476`). No open by
  name, no spare descriptor, no thread-local, and the within path needs no open either: the own fetch meets
  the damage again where it reads it. Hazards: the crate's first `unsafe` block (a dereference of the
  `htsFile` union), tied to htslib's error semantics. CRAM needs no clear if 13.4's CRAM test confirms; else
  CRAM takes O2.

Recommendation: O2. It closes the class with safe code; its one limit needs both a damaged file and a
failed open by name. O4 is the only option with no residual, but it adds the crate's first `unsafe` code,
which §12.3 counted against R. If the operator takes O4, its test (13.4) runs before any other work; if it
is rejected, `REJECTED.md` records why.

Decision: O3, with the tests of 13.4 that hold on today's code: the further-step case and the next fetch's
records (decided 2026-12-11). A failure needs a damaged file and a failed open by name at once; it stops
the run with the open's error and never changes a count. The limit is written in `order.rs` (`read_fetch`)
and `architecture.md` ("Sort order"). O2 is the fix if a real case appears. No option is rejected, so
`REJECTED.md` gets no entry.

### 13.4 Measurement, fixed before the runs

Tests first (they fail on today's code where marked):
- Three named BAM cases, each with a test-only counter that proves the drop (or, for O4, the clear)
  happened, as `WIDE_READS_FOR_TESTS` does:
  - past the end: a truncated BAM copy, a reader opened, the file renamed away (an open by name fails), a
    fetch whose look-ahead meets the cut. Today: an error (fails). After: the unchecked fetch's records and
    Ok. The file renamed back: the next fetch gives a fresh reader's records.
  - a further step: the same with `with_steps_for_tests` at a small step, 64 or fewer records past the bin
    in the first step, and the cut in a later step (today `:386`; fails).
  - within: the cut before the bin's end where the own fetch ends before it. After O2, with the file
    away: the open error (the named limit, asserted); with the file back: the unchecked fetch's records.
    After O4: the unchecked fetch's records with the file away.
- A truncated-CRAM case: whether a fetch after the look-ahead's error, on the same reader, gives a fresh
  reader's records with no reopen. It decides CRAM's path.
- The truncated-BAM test compares the next fetch's records, not only `is_ok()`.
- Taken under O3 (2026-12-11), without the rename-away: the further-step case
  (`a_damaged_block_that_only_the_wide_reads_second_step_reaches_leaves_the_bin_and_the_reader_as_before`:
  the bin's own records, no error, two reads, then a fresh reader's records on the same reader; it fails with
  the reopen in `check_further` taken out), and the next fetch's records in the truncated-BAM test. The
  rename-away cases, the CRAM case and the timing belong to O2 or O4 and did not run.
- Rename-away is deterministic on macOS and Linux (the open descriptor stays valid; `hts_open` by name
  fails). CI has no Windows leg.
- Counts: the whole qa-check; the 18-arm local gate against develop, 0 differences.
- Speed: local timing of the standard arms (rules and judge paths), no arm of 5 s or more over 1.03. O2 adds
  a check on every fetch, so, as the harness rule says, one HPC rules-path cell: IMPACT 1,000 rows x 1 BAM,
  9 repeats against develop's build (the cell most sensitive to the wide read). O4 changes no path that a
  readable file takes; its HPC run is the operator's call.

### 13.5 Stop rule

Stop and return to the operator on any count difference on a readable file, on more conditions than the
chosen option declares, on a timing arm over 1.03, or where O4's test shows that a cleared reader does not
give a fresh reader's records.

### 13.6 State

- 2026-12-11: researched; drafted; reviewed once (Fable: revise; 8 findings taken); the operator chooses
  O2, O4, O1 or O3. No build yet.
- 2026-12-11: PR #458 merged to develop. O3 taken with the tests above, on branch `fix/335-reopen-test` from
  develop. No engine change, so no 18-arm gate and no timing.

### 13.7 Cost log

- Review rounds: 1 (Fable, 2026-12-11). Builds: 1 (the qa-check's). HPC batches: 0.
