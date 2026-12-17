"""PR CI runs on Linux; the macOS jobs run on PRs into main and by hand.

The hosted macOS runners failed to start three times with no fault in the code, and gbcms
runs in production on Linux only. Contracts:

- the Rust unit tests run on Linux, so the crate does not enable pyo3's `extension-module`
  feature, and the build floor is a maturin that sets PYO3_BUILD_EXTENSION_MODULE itself;
- every macOS job runs only on a PR into main or by hand;
- the wheels workflow's comparison runs unless the run is cancelled: it passes when the
  macOS jobs are skipped on a PR into develop, and fails when a job it needs did not pass.
"""

import os
import re
import subprocess
from pathlib import Path

import pytest
import yaml
from packaging.requirements import Requirement
from packaging.version import Version

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[1]
WF = ROOT / ".github" / "workflows"
MAIN_OR_HAND = (
    "github.event_name == 'workflow_dispatch' || "
    "(github.event_name == 'pull_request' && github.base_ref == 'main')"
)
# the workflows whose macOS jobs run on a pull request; the release and the monthly
# check keep theirs as they were
PR_WORKFLOWS = ("test.yml", "wheels.yml")


def _jobs(name):
    return yaml.safe_load((WF / name).read_text())["jobs"]


def test_the_crate_does_not_enable_the_extension_module_feature():
    cargo = tomllib.loads((ROOT / "rust" / "Cargo.toml").read_text())
    pyo3 = cargo["dependencies"]["pyo3"]
    assert "extension-module" not in pyo3["features"], pyo3
    assert "abi3-py310" in pyo3["features"], pyo3


def test_the_build_floor_is_a_maturin_that_sets_the_extension_module_variable():
    requires = tomllib.loads((ROOT / "pyproject.toml").read_text())["build-system"]["requires"]
    (maturin,) = [Requirement(r) for r in requires if Requirement(r).name == "maturin"]
    floors = [Version(s.version) for s in maturin.specifier if s.operator == ">="]
    assert floors and max(floors) >= Version("1.9.4"), str(maturin.specifier)


def test_the_image_installs_a_maturin_at_or_above_that_floor():
    docker = (ROOT / "Dockerfile").read_text()
    assert re.search(r'pip install[^\n]*"maturin\[patchelf\]>=1\.9\.4"', docker)


def test_the_rust_unit_tests_run_on_linux_with_a_libpython():
    job = _jobs("test.yml")["rust-test"]
    assert job["runs-on"] == "ubuntu-latest", job["runs-on"]
    uses = [str(s.get("uses", "")) for s in job["steps"]]
    assert any(u.startswith("actions/setup-python@") for u in uses), uses
    runs = "\n".join(str(s.get("run", "")) for s in job["steps"])
    assert "cargo test" in runs
    assert "libclang-dev" in runs and "apt-get install" in runs


def test_the_judges_graph_tests_run_on_linux_as_the_wheel_is_built():
    # the judge's fill runs in a copy the CPU chooses (AVX2 on these x86 runners); only an
    # optimised build vectorises it, so its cell-for-cell test runs in the release profile
    job = _jobs("test.yml")["rust-test"]
    runs = "\n".join(str(s.get("run", "")) for s in job["steps"])
    assert "cargo test --release judge::graph" in runs, runs


def test_no_macos_job_in_the_pr_workflows_runs_on_a_pull_request_into_develop():
    for name in PR_WORKFLOWS:
        for job_name, job in _jobs(name).items():
            runner = yaml.safe_dump(job.get("runs-on"))
            if "macos" not in runner:
                continue
            assert job.get("if") == MAIN_OR_HAND, (name, job_name, job.get("if"))
            assert "matrix" not in str(job.get("if")), (name, job_name)


def test_the_test_matrix_has_no_macos_leg_and_its_own_job_keeps_the_leg():
    jobs = _jobs("test.yml")
    legs = jobs["test"]["strategy"]["matrix"]["include"]
    assert all(leg["os"] == "ubuntu-latest" for leg in legs), legs
    mac = jobs["test-macos"]
    assert mac["runs-on"] == "macos-latest"
    assert "--group test" in "\n".join(str(s.get("run", "")) for s in mac["steps"])


def test_the_wheels_comparison_runs_unless_cancelled_and_reads_the_macos_condition():
    compare = _jobs("wheels.yml")["compare"]
    assert {"rocky", "macos-build", "macos-test"} <= set(compare["needs"])
    # a job that failed or never started fails the check instead of skipping it
    assert str(compare["if"]).strip() == "${{ !cancelled() }}", compare["if"]
    env = compare["env"]
    assert env["MACOS"] == "${{ " + MAIN_OR_HAND + " }}", env["MACOS"]
    assert env["ROCKY"] == "${{ needs.rocky.result }}"
    assert env["MACOS_BUILD"] == "${{ needs.macos-build.result }}"
    assert env["MACOS_TEST"] == "${{ needs.macos-test.result }}"
    run = "\n".join(str(s.get("run", "")) for s in compare["steps"])
    # 7 Rocky environments; 9 with the 2 macOS Pythons
    assert 'if [ "$MACOS" = true ]; then EXPECTED=9; else EXPECTED=7; fi' in run
    assert 'test "$(ls | wc -l)" -eq "$EXPECTED"' in run


@pytest.mark.parametrize(
    ("macos", "rocky", "build", "test", "passes"),
    [
        ("false", "success", "skipped", "skipped", True),  # a PR into develop
        ("true", "success", "success", "success", True),  # a release PR or a run by hand
        ("true", "success", "failure", "skipped", False),  # the macOS build failed
        ("true", "success", "cancelled", "skipped", False),  # no macOS runner started it
        ("true", "success", "success", "failure", False),  # a macOS install test failed
        ("true", "success", "skipped", "skipped", False),  # macOS expected, never ran
        ("false", "success", "success", "success", False),  # macOS ran where it should not
        ("false", "failure", "skipped", "skipped", False),  # a Linux check failed
        ("true", "skipped", "success", "success", False),  # the Linux build failed
    ],
)
def test_the_wheels_comparison_fails_when_a_job_it_needs_did_not_pass(
    macos, rocky, build, test, passes
):
    steps = _jobs("wheels.yml")["compare"]["steps"]
    script = next(s["run"] for s in steps if s.get("name") == "The jobs this run needs passed")
    env = {
        "PATH": os.environ["PATH"],
        "MACOS": macos,
        "ROCKY": rocky,
        "MACOS_BUILD": build,
        "MACOS_TEST": test,
    }
    # GitHub runs a step's script with bash -eo pipefail
    proc = subprocess.run(
        ["bash", "--noprofile", "--norc", "-eo", "pipefail", "-c", script],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert (proc.returncode == 0) == passes, (proc.returncode, proc.stdout, proc.stderr)


def test_the_wheels_digest_count_matches_the_jobs_that_write_them():
    jobs = _jobs("wheels.yml")
    assert len(jobs["rocky"]["strategy"]["matrix"]["include"]) == 7
    assert len(jobs["macos-test"]["strategy"]["matrix"]["python"]) == 2


def test_the_release_workflow_keeps_its_macos_wheel_job_unconditioned():
    assert "if" not in _jobs("release.yml")["macos"]
