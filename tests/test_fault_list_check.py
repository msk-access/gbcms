"""scripts/check_fault_list.py, run as CI runs it: on a description and the two ends of a branch."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "check_fault_list.py"
PY, RS = "tests/test_a.py", "rust/src/a.rs"
OLD_PY = "def test_old():\n    assert f(1)\n"
OLD_RS = "#[test]\nfn old_rust() { assert!(f(1)); }\n"
NEW_PY = OLD_PY + "\n\nclass TestB:\n    def test_new(self):\n        assert f(2)\n"
NEWER_PY = NEW_PY + "\n\nasync def test_newer():\n    assert f(3)\n"
NEW_RS = (
    OLD_RS
    + '#[rstest]\n#[case(2,\n  3)]\n// why\nfn new_rust(#[case] a: u8) { g("fn no_test()"); }\n'
)

pytestmark = pytest.mark.skipif(shutil.which("git") is None, reason="git is not installed")


def _check(repo, description, changes):
    """Commit the old tests, then `changes` (a path to its new text, None to delete it)."""
    env = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull}

    def git(*args):
        identity = ("-c", "user.name=a", "-c", "user.email=a@b.c")
        subprocess.run(
            ["git", *identity, *args], cwd=repo, env=env, check=True, capture_output=True
        )

    git("init", "-q")
    for texts in ({PY: OLD_PY, RS: OLD_RS}, changes):
        for path, text in texts.items():
            (repo / path).parent.mkdir(parents=True, exist_ok=True)
            (repo / path).unlink() if text is None else (repo / path).write_text(text)
        git("add", "-A")
        git("commit", "-q", "--allow-empty", "-m", "c")
    (repo / "description.md").write_bytes(description.encode())
    return subprocess.run(
        [sys.executable, str(SCRIPT), "description.md", "HEAD~1", "HEAD"],
        cwd=repo,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.parametrize(
    ("description", "changes", "says"),
    [
        pytest.param("", {PY: NEW_PY}, "test_new is on no line", id="no list"),
        pytest.param("- a: `test_new`", {PY: NEWER_PY}, "test_newer is on no line", id="left out"),
        pytest.param("", {RS: NEW_RS}, "new_rust is on no line", id="a Rust test left out"),
        pytest.param(
            "Why.\n\n- a: `test_new`", {PY: NEW_PY}, "test_new is on no line", id="list not on top"
        ),
        pytest.param(
            "- a: `test_new`, `test_newer`", {PY: NEWER_PY}, "names 2 tests", id="two on one line"
        ),
        pytest.param(
            "- a: `test_new`\n- b: `test_nwe`", {PY: NEW_PY}, "names no test", id="a wrong name"
        ),
        pytest.param("- a: `test_new`\n- b", {PY: NEW_PY}, "names no test", id="no name"),
        pytest.param(
            "",
            {"tests/test_b.py": OLD_PY},
            "test_old is on no line",
            id="an old name, a second file",
        ),
    ],
)
def test_a_branch_that_breaks_the_rule_fails(tmp_path, description, changes, says):
    proc = _check(tmp_path, description, changes)
    assert (proc.returncode, says in proc.stdout) == (1, True), (proc.stdout, proc.stderr)


@pytest.mark.parametrize(
    ("description", "changes"),
    [
        pytest.param(
            "\r\n- a: `f` takes 2: `test_new`\r\n- b: `tests/test_a.py::test_newer`\r\n"
            "* c: `new_rust`\r\n\r\nWhy.\r\n\r\n- not a fault\r\n",
            {PY: NEWER_PY, RS: NEW_RS},
            id="one line for each new test",
        ),
        pytest.param(
            "- a: `test_new`\n- b, a new row: `test_old`",
            {PY: NEW_PY.replace("f(1)", "f(4)")},
            id="a line for an old test's new row",
        ),
        pytest.param(
            "- a summary", {PY: OLD_PY.replace("f(1)", "f(4)")}, id="only an old test edited"
        ),
        pytest.param("", {PY: None, "tests/test_b.py": OLD_PY}, id="a test moved to another file"),
        pytest.param("", {"tests/helpers.py": NEW_PY, "README.md": "x"}, id="no test file"),
    ],
)
def test_a_branch_that_keeps_the_rule_passes(tmp_path, description, changes):
    proc = _check(tmp_path, description, changes)
    assert proc.returncode == 0, (proc.stdout, proc.stderr)
