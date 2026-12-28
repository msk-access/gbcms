---
description: Git conventions for gbcms development
alwaysApply: true
---

# Git Conventions

## Conventional Commits (MANDATORY)

All commits MUST follow conventional commits format:

```
<type>(<scope>): <description>

[optional body]
```

| Type | Use For |
|---|---|
| `feat` | New feature (counting, annotation, CLI option) |
| `fix` | Bug fix |
| `refactor` | Code restructuring without behavior change |
| `docs` | Documentation only (mkdocs, docstrings) |
| `test` | Adding/fixing tests |
| `chore` | Build, CI, dependency updates |
| `style` | Formatting (black, ruff) |
| `release` | Version bumps and release prep |

**Scopes** (optional but encouraged):
`rust`, `cli`, `pipeline`, `io`, `models`, `normalize`, `rna`, `gtf`, `asjd`,
`mfsd`, `rescue`, `docs`, `ci`, `nf`, `stubs`

**Examples:**
- `feat(rna): add GTF-based transcript annotation`
- `fix(rust): portable COITree metadata access via Borrow trait`
- `docs(cli): add --rescue-mnp-threshold boundary semantics`
- `release: bump version to 5.0.0`

## Branch Naming

```
feature/<scope>-<description>    # feature/rna-v5
fix/<scope>-<description>        # fix/coitree-metadata
docs/<description>               # docs/rna-annotation
release/<version>                # release/5.0.0
hotfix/<version>                 # hotfix/5.0.1
```

## Git Flow

```
main          ← stable releases (tagged X.Y.Z)
  └── develop      ← integration branch (target for PRs)
       └── feature/*   ← individual features/fixes
```

- Branch from `develop`: `git checkout -b feature/my-thing develop`
- Merge with `--no-ff`; never push directly to `main`
- Releases go through PR: `release/X.Y.Z` → `main`

## Issues

An issue's comments are its working record; the repo is what agents read.

- **Close only after the outcome is in the repo.** The decision goes in the read-rule
  register (`docs/reference/read-judgment.md`) or a proposal doc, with the numbers that
  decided it. Rejected ideas go in `.agents/learnings/REJECTED.md`, and shipped changes in
  `CHANGELOG.md`. The closing comment links each place.
- **Search closed issues before a fix, proposal or decision**, alongside `REJECTED.md`:
  `gh search issues --repo msk-access/gbcms --state closed "<terms>"`. Their comments hold
  the measurements behind past decisions.
- **Group related work as sub-issues** (operator, 2026-09-25): a parent issue with one sub-issue
  per ticket, nested as needed, never one combined issue or a checklist. Each cycle gets a
  tracking issue with every ticket under it. `gh issue create --parent N` for a new issue;
  `gh issue edit N --parent P` or `--add-sub-issue` for an existing one (gh 2.9x or newer).

## CI

PR CI runs on Linux. The macOS jobs run on PRs into `main` and by hand (decided 2026-12-02). Run the
Wheels workflow by hand on a PR that changes the engine's maths or the order of its floating-point
steps, before the merge: it checks that the Mac and Linux write the same bytes.

PR CI runs only the pytest leg (Ubuntu, Python 3.11) on a change to markdown files only, where every
changed file ends in `.md`; lint, the Rust tests and the image checks are skipped, and any other
file runs all of it (decided 2026-12-02).

## Standing answers (decided 2026-12-28)

Act on these two without a question, and on nothing else. They cover only what can be undone; in doubt,
ask. Say which one you used in one line of the PR's description, right below its fault list.
1. **Where a fix goes.** Fix a fault that this PR caused in this PR. For an older fault, draft a ticket,
   show it to the operator, and do no work on it until the operator picks it.
2. **Commit.** When the qa-check gate passes, commit on the work branch. Then ask one question for the
   push and the PR together: the repository is public, so a push cannot be taken back.

## Merging

The repository disallows GitHub auto-merge. Merge only when the operator asks (2026-10-26: "Use gh
to merge", "when I ask"): check the PR's checks once with `gh pr checks <n> --repo
msk-access/gbcms`; if they are green, run `gh pr merge <n> --repo msk-access/gbcms --merge` (a
merge commit, as for earlier PRs); if they are pending, say so and wait to be asked again. Never
poll CI from the session. Keep Auto-fix on, so failures, conflicts and review comments wake the
session. After a merge, run the retirement checklist (`docs/harness/measurement-harness.md`).

**Read the bot review as well as the checks** (decided 2026-11-02). Before you call a PR ready or merge
it, read the bot's summary (an issue comment) and every inline comment (`gh api --paginate
repos/msk-access/gbcms/pulls/<n>/comments`). Report each finding to the operator with your verdict: valid
and fixed, valid and ticketed, or not valid and why. A finding left unread blocks the merge as a failing
check does. Never report the bot's state from memory or from the app's PR status, which does not show the
bot's comments: read them with `gh` first, and if none is posted yet, say when you looked.

**Ask CodeRabbit for its review** (rule since 2026-12-17). The bot that reviews PRs to `develop` is
CodeRabbit; Greptile has posted on none since #466. CodeRabbit does not review a PR whose base is not
the default branch until it is asked. Right after you open a PR to `develop`, post the comment
`@coderabbitai review` (`gh pr comment <n> --body "@coderabbitai review"`), then read its review as
above. If Greptile also posts, read it too. Before you call the PR ready or merge it, check that
CodeRabbit has finished a review of the PR's head: its check named "CodeRabbit" on the head has passed
(`gh pr checks <n>`; it stays pending while the review runs), and its latest review names the head
(`gh pr view <n> --json reviews,headRefOid`: the review's `commit.oid`; when it finds nothing it may post
no review, and then its summary says "between <base> and <head>"). A summary that names the head while
it still says it is processing does not count. If later commits are not reviewed, post
`@coderabbitai review` again, wait for that review to finish, and read its findings.

## Shared checkout hazards

- **Review and workflow subagents may change git state.** They run in the session's current
  directory, in the same working tree unless started with `isolation: 'worktree'`. One ran `git
  stash` and silently reverted uncommitted engine edits (found only because a later scripted
  edit's `assert` failed); another checked out the reviewed SHA, so the next commit landed on a
  detached HEAD and `git push` printed "Everything up-to-date" while the remote stayed behind.
  Commit (or tag your stash) before you launch a same-checkout workflow, or give agents that run
  git commands `isolation: 'worktree'`; launch review workflows from the main checkout, never from
  a worktree. After any workflow check `git status`, `git stash list` and `git branch
  --show-current` (empty means detached), and verify a push by comparing `git ls-remote` with
  `HEAD`, not by push's exit code.
- **An `isolation: 'worktree'` agent starts from `origin/main`, not develop.** A #334 build
  (2026-11-25) started from the 6.7.0 release merge, 42 commits behind develop, and its report said
  "from develop 6ffde565"; a review found it from `_rs.build_commit()`. The brief's first step is
  `git checkout -b <branch> <develop sha>` in the new worktree, before any edit, and the report
  gives `git log -1 --format=%h`; every review checks `gbcms._rs.build_commit()` against that sha.
- **Concurrent sessions write `.agents/memory/`** (the Claude recall directory is a symlink to
  it), so `git add -A` sweeps another session's in-flight memory edits into your commit. Stage
  explicit paths only; leave `.agents/memory/` changes you did not make unstaged.
- **Gate exit codes.** `cmd | tail && git commit` commits when `cmd` fails (qa-check skill).

## Commit Discipline

- **Atomic commits**: One logical change per commit
- **Never commit**: `.venv/`, `__pycache__/`, `*.parquet` data files, `htmlcov/`
- **Run before every commit**: the qa-check gate (all of it; a markdown-only commit runs the
  rebuild and pytest only, decided 2026-12-02)
- **Squash** trial-and-error commits before merging to `main`
