"""PR CI runs on Linux; the macOS jobs run on PRs into main and by hand.

The hosted macOS runners failed to start three times with no fault in the code, and gbcms
runs in production on Linux only. Contracts:

- the Rust unit tests run on Linux, so the crate does not enable pyo3's `extension-module`
  feature, and the build floor is a maturin that sets PYO3_BUILD_EXTENSION_MODULE itself;
- every macOS job runs only on a PR into main or by hand;
- the wheels workflow's comparison still runs when the macOS jobs are skipped, and fails
  when one of them failed.
"""

import re
from pathlib import Path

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


def test_the_wheels_comparison_runs_on_linux_alone_and_fails_on_a_failed_macos_job():
    compare = _jobs("wheels.yml")["compare"]
    needs = set(compare["needs"])
    assert {"rocky", "macos-build", "macos-test"} <= needs
    cond = " ".join(str(compare["if"]).split())
    assert "!cancelled()" in cond and "needs.rocky.result == 'success'" in cond
    # a failed macOS build or test is neither success nor skipped-together
    assert "needs.macos-build.result == 'success' && needs.macos-test.result == 'success'" in cond
    assert "needs.macos-build.result == 'skipped' && needs.macos-test.result == 'skipped'" in cond
    run = "\n".join(str(s.get("run", "")) for s in compare["steps"])
    assert 'test "$(ls | wc -l)" -eq "$EXPECTED"' in run
    env = next(s["env"] for s in compare["steps"] if "env" in s)
    # 7 Rocky environments; 9 with the 2 macOS Pythons
    assert "&& 9 || 7" in env["EXPECTED"]


def test_the_wheels_digest_count_matches_the_jobs_that_write_them():
    jobs = _jobs("wheels.yml")
    assert len(jobs["rocky"]["strategy"]["matrix"]["include"]) == 7
    assert len(jobs["macos-test"]["strategy"]["matrix"]["python"]) == 2


def test_the_release_workflow_keeps_its_macos_wheel_job_unconditioned():
    assert "if" not in _jobs("release.yml")["macos"]
