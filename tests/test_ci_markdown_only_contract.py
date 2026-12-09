"""A change to markdown files only runs one pytest leg in the Tests workflow.

The contract tests read `docs/`, `.agents/`, `nextflow/` and the README, so a markdown change
must still run pytest, and no other job reads markdown that pytest does not read too. Contracts:

- the `changes` job says whether every changed file ends in `.md`: for a pull request the
  files on the PR's side of the merge base, for a push the range it pushed, never for a manual
  run, and never when the range is unknown or empty (those run everything);
- on a markdown-only change the `test` job runs the Python 3.11 leg alone: the other legs start,
  skip every step and pass, so every leg keeps its check name;
- `lint`, `rust-test`, `docker-test` and the image comparison are skipped (a job skipped by `if:`
  counts as passed for a required check);
- there is no `paths-ignore`: a workflow that a path filter skips reports no checks at all, so a
  required check would wait for ever.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / ".github" / "workflows" / "test.yml"
GATED = "needs.changes.outputs.markdown_only != 'true'"
RUN_LEG = "${{ needs.changes.outputs.markdown_only != 'true' || matrix.python-version == '3.11' }}"
STEP_GATE = "env.RUN_LEG == 'true'"
ZERO_SHA = "0" * 40
UNKNOWN_SHA = "deadbeef" * 5

needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git is not installed")


def _workflow():
    return yaml.safe_load(WORKFLOW.read_text())


def _jobs():
    return _workflow()["jobs"]


def _needs(job):
    needs = job.get("needs", [])
    return [needs] if isinstance(needs, str) else list(needs)


def _script(job_name, step_name):
    steps = _jobs()[job_name]["steps"]
    return next(s["run"] for s in steps if s.get("name") == step_name)


def _bash(script, env, cwd=None):
    # GitHub runs a step's script with bash -eo pipefail
    return subprocess.run(
        ["bash", "--noprofile", "--norc", "-eo", "pipefail", "-c", script],
        env=env,
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )


def _classify(tmp_path, paths):
    """Run the classification step on a list of paths: (markdown_only, stdout)."""
    changed = tmp_path / "changed-files"
    changed.write_bytes(b"".join(p.encode() + b"\0" for p in paths))
    output = tmp_path / "github-output"
    output.write_text("")
    env = {"PATH": os.environ["PATH"], "CHANGED_FILES": str(changed), "GITHUB_OUTPUT": str(output)}
    proc = _bash(_script("changes", "Classify the change"), env)
    assert proc.returncode == 0, (proc.returncode, proc.stdout, proc.stderr)
    lines = output.read_text().splitlines()
    assert len(lines) == 1 and lines[0] in ("markdown_only=true", "markdown_only=false"), lines
    return lines[0] == "markdown_only=true", proc.stdout


# ── the classification ───────────────────────────────────────────────────────


@pytest.mark.parametrize(
    ("paths", "markdown_only"),
    [
        pytest.param(["docs/reference/read-judgment.md", "docs/index.md"], True, id="docs only"),
        pytest.param(
            [".agents/skills/qa-check/SKILL.md", ".agents/rules/git-conventions.md", "AGENTS.md"],
            True,
            id=".agents markdown only",
        ),
        pytest.param(["CHANGELOG.md"], True, id="one top-level markdown file"),
        pytest.param(["docs/a b.md", "docs/odd\nname.md"], True, id="spaces and a newline"),
        pytest.param(["docs/a.md", "src/gbcms/cli.py"], False, id="markdown and one .py"),
        pytest.param(["mkdocs.yml"], False, id="mkdocs.yml alone"),
        pytest.param([".github/workflows/test.yml", "docs/a.md"], False, id="a workflow"),
        pytest.param(["scripts/wheel_fixture_run.py"], False, id="a script"),
        pytest.param(["docs/img/flow.png"], False, id="an image in docs"),
        pytest.param(["README.MD"], False, id="a capital extension is not markdown"),
        pytest.param(["docs/a.md.bak"], False, id="a suffix after .md"),
        pytest.param(["docs/page.mdx"], False, id="mdx is not markdown"),
        pytest.param([], False, id="an empty list"),
    ],
)
def test_the_classification_is_markdown_only_when_every_path_ends_in_md(
    tmp_path, paths, markdown_only
):
    assert _classify(tmp_path, paths)[0] is markdown_only


def test_the_classification_names_at_most_five_code_paths(tmp_path):
    _, out = _classify(tmp_path, [f"src/m{i}.py" for i in range(20)])
    assert out.count("code: ") == 5, out


def test_a_missing_list_is_code(tmp_path):
    output = tmp_path / "github-output"
    output.write_text("")
    env = {
        "PATH": os.environ["PATH"],
        "CHANGED_FILES": str(tmp_path / "never-written"),
        "GITHUB_OUTPUT": str(output),
    }
    proc = _bash(_script("changes", "Classify the change"), env)
    assert proc.returncode == 0, proc.stderr
    assert output.read_text() == "markdown_only=false\n"


# ── the list of changed files, in a real repository ──────────────────────────


@pytest.fixture
def repo(tmp_path):
    """A repository whose commits cover each shape of range the listing step reads.

    main:    c1 -- c2 (docs/x.md) -- c3 (a.py renamed to a.md, README.md) -- c4 (src/b.py)
    pr:      c1 -- p1 (docs/y.md)
    pr-code: c1 -- p1 -- p2 (src/c.py)
    """
    root = tmp_path / "repo"
    root.mkdir()
    env = {
        "PATH": os.environ["PATH"],
        "HOME": str(tmp_path),
        "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_NOSYSTEM": "1",
        "GIT_AUTHOR_NAME": "t",
        "GIT_AUTHOR_EMAIL": "t@example.org",
        "GIT_COMMITTER_NAME": "t",
        "GIT_COMMITTER_EMAIL": "t@example.org",
    }

    def git(*args):
        proc = subprocess.run(
            ["git", *args], cwd=root, env=env, capture_output=True, text=True, check=False
        )
        assert proc.returncode == 0, (args, proc.stderr)
        return proc.stdout.strip()

    def commit(message, files):
        for name, text in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
        git("add", "-A")
        git("commit", "-q", "-m", message)
        return git("rev-parse", "HEAD")

    git("init", "-q", "-b", "main")
    sha = {"c1": commit("c1", {"a.py": "x = 1\n", "docs/x.md": "one\n", "README.md": "r\n"})}
    git("branch", "pr")
    sha["c2"] = commit("c2", {"docs/x.md": "two\n"})
    git("mv", "a.py", "a.md")
    sha["c3"] = commit("c3", {"README.md": "r2\n"})
    sha["c4"] = commit("c4", {"src/b.py": "y = 2\n"})
    git("switch", "-q", "pr")
    sha["p1"] = commit("p1", {"docs/y.md": "y\n"})
    git("switch", "-q", "-c", "pr-code")
    sha["p2"] = commit("p2", {"src/c.py": "z = 3\n"})
    git("switch", "-q", "main")
    return {"root": root, "sha": sha}


def _list_and_classify(repo, tmp_path, **event):
    changed = tmp_path / "list" / "changed-files"
    changed.parent.mkdir(exist_ok=True)
    env = {
        "PATH": os.environ["PATH"],
        "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_NOSYSTEM": "1",
        "CHANGED_FILES": str(changed),
        "EVENT_NAME": "",
        "BASE_SHA": "",
        "HEAD_SHA": "",
        "BEFORE_SHA": "",
        "AFTER_SHA": "",
    }
    env.update(event)
    proc = _bash(_script("changes", "List the changed files"), env, cwd=repo["root"])
    assert proc.returncode == 0, (proc.returncode, proc.stdout, proc.stderr)
    paths = {p.decode() for p in changed.read_bytes().split(b"\0") if p}
    markdown_only, _ = _classify(tmp_path, sorted(paths))
    return paths, markdown_only


@needs_git
def test_a_push_lists_the_range_it_pushed(repo, tmp_path):
    sha = repo["sha"]
    paths, md = _list_and_classify(
        repo, tmp_path, EVENT_NAME="push", BEFORE_SHA=sha["c1"], AFTER_SHA=sha["c2"]
    )
    assert paths == {"docs/x.md"} and md is True


@needs_git
def test_a_push_that_renames_code_to_markdown_counts_as_code(repo, tmp_path):
    sha = repo["sha"]
    paths, md = _list_and_classify(
        repo, tmp_path, EVENT_NAME="push", BEFORE_SHA=sha["c2"], AFTER_SHA=sha["c3"]
    )
    assert paths == {"a.py", "a.md", "README.md"}, paths
    assert md is False


@needs_git
def test_a_push_of_several_commits_lists_all_of_them(repo, tmp_path):
    sha = repo["sha"]
    paths, md = _list_and_classify(
        repo, tmp_path, EVENT_NAME="push", BEFORE_SHA=sha["c1"], AFTER_SHA=sha["c4"]
    )
    assert {"src/b.py", "docs/x.md", "README.md", "a.py", "a.md"} == paths
    assert md is False


@needs_git
@pytest.mark.parametrize(
    "before",
    [ZERO_SHA, UNKNOWN_SHA],
    ids=["a new branch", "a force-push that dropped the old tip"],
)
def test_a_push_with_no_earlier_commit_to_compare_with_counts_as_code(repo, tmp_path, before):
    paths, md = _list_and_classify(
        repo, tmp_path, EVENT_NAME="push", BEFORE_SHA=before, AFTER_SHA=repo["sha"]["c2"]
    )
    assert paths == set() and md is False


@needs_git
def test_a_pull_request_lists_its_own_files_not_what_the_base_gained(repo, tmp_path):
    sha = repo["sha"]
    # main moved on with code (c2 to c4) after the PR branched at c1; a plain diff of the two
    # tips would list that code, and the PR's own markdown file would not be markdown only
    paths, md = _list_and_classify(
        repo, tmp_path, EVENT_NAME="pull_request", BASE_SHA=sha["c4"], HEAD_SHA=sha["p1"]
    )
    assert paths == {"docs/y.md"} and md is True


@needs_git
def test_a_pull_request_that_adds_code_is_not_markdown_only(repo, tmp_path):
    sha = repo["sha"]
    paths, md = _list_and_classify(
        repo, tmp_path, EVENT_NAME="pull_request", BASE_SHA=sha["c4"], HEAD_SHA=sha["p2"]
    )
    assert paths == {"docs/y.md", "src/c.py"} and md is False


@needs_git
def test_a_pull_request_with_an_unknown_base_counts_as_code(repo, tmp_path):
    paths, md = _list_and_classify(
        repo,
        tmp_path,
        EVENT_NAME="pull_request",
        BASE_SHA=UNKNOWN_SHA,
        HEAD_SHA=repo["sha"]["p1"],
    )
    assert paths == set() and md is False


@needs_git
def test_a_manual_run_counts_as_code(repo, tmp_path):
    paths, md = _list_and_classify(
        repo, tmp_path, EVENT_NAME="workflow_dispatch", AFTER_SHA=repo["sha"]["c2"]
    )
    assert paths == set() and md is False


# ── the workflow's shape ─────────────────────────────────────────────────────


def test_the_workflow_has_no_path_filters_and_still_runs_by_hand():
    triggers = _workflow()[True]  # YAML 1.1 reads the key `on` as True
    for event in ("push", "pull_request"):
        assert not {"paths", "paths-ignore"} & set(triggers[event]), event
    assert "workflow_dispatch" in triggers
    # and no trigger of any kind carries a filter that would skip the whole workflow
    assert all("paths" not in str(cfg or {}) for cfg in triggers.values()), triggers


def test_the_changes_job_reads_the_event_through_env_and_exports_the_answer():
    job = _jobs()["changes"]
    assert job["outputs"] == {"markdown_only": "${{ steps.classify.outputs.markdown_only }}"}
    for step in job["steps"]:
        assert "${{" not in str(step.get("run", "")), step.get("name")
    listing = next(s for s in job["steps"] if s.get("name") == "List the changed files")
    assert {"EVENT_NAME", "BASE_SHA", "HEAD_SHA", "BEFORE_SHA", "AFTER_SHA"} <= set(listing["env"])
    checkout = job["steps"][0]
    assert checkout["with"]["fetch-depth"] == 0, "the base of a PR must be in the clone"


def test_a_markdown_only_change_runs_one_pytest_leg_and_other_changes_run_all_three():
    job = _jobs()["test"]
    assert _needs(job) == ["changes"]
    assert job["env"]["RUN_LEG"] == RUN_LEG
    legs = job["strategy"]["matrix"]["include"]

    def runs(leg, markdown_only):
        # RUN_LEG, as the expression above reads for this leg
        return (not markdown_only) or leg["python-version"] == "3.11"

    one = [leg for leg in legs if runs(leg, True)]
    assert len(one) == 1, one
    assert (one[0]["os"], one[0]["python-version"]) == ("ubuntu-latest", "3.11")
    assert [leg for leg in legs if runs(leg, False)] == legs and len(legs) == 3
    # the leg that runs builds the extension and runs pytest
    steps = "\n".join(str(s.get("run", "")) for s in job["steps"])
    assert "maturin build" in steps and "pytest" in steps


def test_every_step_of_the_test_job_waits_for_its_leg_and_the_legs_keep_their_names():
    job = _jobs()["test"]
    assert "name" not in job, "a name here would rename every leg's check"
    for step in job["steps"]:
        if step.get("name") == "Upload coverage to Codecov":
            assert step["if"] == "matrix.python-version == '3.11'"
        else:
            assert step.get("if") == STEP_GATE, step.get("name")


def test_the_jobs_a_markdown_only_change_skips_wait_for_the_classification():
    jobs = _jobs()
    for name in ("lint", "rust-test", "docker-test"):
        assert "changes" in _needs(jobs[name]), name
        assert jobs[name].get("if") == GATED, name
    # skipped with the job it needs, and it must not run on its own
    assert _needs(jobs["docker-compare"]) == ["docker-test"]
    assert "if" not in jobs["docker-compare"]


def test_the_macos_job_does_not_wait_for_the_classification():
    assert "needs" not in _jobs()["test-macos"]


def test_every_job_is_the_classifier_or_one_the_change_decides():
    """A job added later must be gated, or named here as one that always runs."""
    jobs = _jobs()
    always = {"changes", "test", "test-macos"}  # test gates its own steps; macOS is PR-into-main
    assert set(jobs) == always | {"lint", "rust-test", "docker-test", "docker-compare"}
    for name in set(jobs) - always:
        gated, queue = False, [name]
        while queue:
            current = queue.pop()
            if "changes" in _needs(jobs[current]) and jobs[current].get("if") == GATED:
                gated = True
            queue.extend(_needs(jobs[current]))
        assert gated, f"{name} runs on a markdown-only change"
