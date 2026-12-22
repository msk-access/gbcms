---
name: qa-check
description: "The pre-commit and pre-merge DEV gate: ruff, CI's black, mypy, clippy, cargo test (debug, then the judge's graph tests in release), pytest (with the agent-skill checks), a staged-data-file guard, every exit code read. Use before every commit or merge. Developer QA, not genomic QC (see read-filters-qc)."
---

# qa-check

The one home of the lint and test gate. Fix order: ruff → black → mypy → clippy.

**A commit that changes only markdown files (`*.md`) runs the rebuild and pytest only**
(decided 2026-12-02). Contract tests read `docs/` (every `docs/**/*.md`), `nextflow/`, the
README and `.agents/` (skill frontmatter, and every code name a skill or rule mentions), so a
moved or reworded file can fail them. pytest imports the extension, so rebuild it for the
branch first and check that it is fresh (rust-python-ffi skill). ruff, black, mypy, clippy and
cargo test read no markdown, so they are skipped. A commit with any other file (a skill's script,
a `.nf` file, a workflow, `mkdocs.yml`) runs all of it.

```bash
ruff check src/ tests/;                          echo "ruff rc=$?"
uvx --from 'black>=26.5' black --check src/ tests/; echo "black rc=$?"   # CI's black, not the venv's
mypy src/;                                       echo "mypy rc=$?"
(cd rust && cargo clippy --all-targets -- -D warnings; echo "clippy rc=$?"; cargo test; echo "cargo test rc=$?")
(cd rust && cargo test --release judge::graph; echo "cargo test release rc=$?")   # as CI's release step
python -m pytest tests/ --no-header -q > /tmp/pytest.log 2>&1; echo "pytest rc=$?"; tail -3 /tmp/pytest.log
git status && git diff --stat
git diff --cached --name-only | grep -Ei '\.(parquet|bam|bai|cram|crai|tsv|csv|maf|dat|vcf|bcf|sam|bed|fastq|fq)(\.(gz|bgz))?$' | grep -v '^tests/testdata/'   # must be empty (the pre-commit hook enforces it)
```

**The release graph tests run here too** (decided 2026-12-21). Some of the judge's graph tests run
only in an optimised build: the scan oracle's long draws (reads of 65 to 256 bases, the production
lengths) are ignored in a debug build, and the AVX2 fill is tested cell for cell only where the CPU
has AVX2. CI runs them in its release step; with local-first work they run before each commit too.

**Read every exit code; never gate on a pipe.** `pytest | tail && git commit` commits when
pytest fails, because the pipeline's status is `tail`'s (it happened: a failing fixture was
committed). Redirect to a log and test `$?`, or `set -o pipefail`. The same holds for
`cargo test | grep`. Read a background gate's result in a step of its own, and commit only in the
next step: printing the result and committing in one command commits before anyone reads it (it
happened: `cat gate.out; git commit` committed over `pytest=1`). The gate covers the tree it ran
on: an edit made after it, docs included, needs the gate again before the commit (it happened: a
plan paragraph added while the gate ran was committed ungated). `git cherry-pick`, `git merge`
and `git rebase` make commits too: use `git cherry-pick --no-commit` or `git merge --no-commit`,
run the gate, then commit (it happened: two cherry-picked rule commits were made before the gate
ran on their new tree).

**Lint tools** run at CI's versions. The shared `.venv`'s black (25.9) lags CI's latest and
disagrees on some formatting; CI installs the newest from the `dev` group. A fresh scratch venv
from that group (rust-python-ffi) has the right ones; `uvx --from 'black>=26.5' black` works
anywhere. For clippy, `rustup update stable` first (CI uses stable; a stale local clippy missed
a lint that failed CI under `-D warnings`). `ruff` and `mypy` have shown no skew.

Report on pass:
```
✅ QA PASS — ruff clean · black formatted · mypy 0 · pytest pass · cargo test pass · release graph tests pass · clippy clean · tree clean
```

(Exact test counts drift; assert "all pass," not a hardcoded number.)
