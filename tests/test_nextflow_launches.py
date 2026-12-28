"""The Nextflow pipeline, launched as a user launches it, with the installed gbcms and no container.

Each launch in `testdata/nextflow_launches.yml` holds its samplesheet, its arguments and all it must
show: the exit code, every task with the whole command it ran, every published file with its number
of variant rows, and every line the pipeline prints. IN stands for the folder of input files. The
counts themselves are tested elsewhere.

The launches need `nextflow` on the PATH and are skipped without it. CI runs them on the Python 3.11
leg, which sets NEXTFLOW_LAUNCHES: there a missing `nextflow` fails.
"""

import os
import re
import shutil
import signal
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pysam
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "testdata"
GROUPS = yaml.safe_load((DATA / "nextflow_launches.yml").read_text())
DNA_DEFAULTS = GROUPS.pop("defaults")
LAUNCHES = {name: launch for group in GROUPS.values() for name, launch in group.items()}
# Lines about Nextflow itself or this computer, not about the pipeline.
NOT_OURS = r"\s*$|=+$|N E X T F L O W|Launching |WARN: (Task runtime metrics|Graphviz) "

pytestmark = pytest.mark.skipif(
    shutil.which("nextflow") is None and os.environ.get("NEXTFLOW_LAUNCHES") != "true",
    reason="nextflow is not installed",
)


def _write_inputs(folder: Path) -> None:
    """The repository's two BAMs, under every index name the pipeline looks for, and the lists."""
    shutil.copy(DATA / "integration_test_reference.fa", folder / "ref.fa")
    shutil.copy(DATA / "integration_test_reference.fa.fai", folder / "ref.fa.fai")
    shutil.copy(DATA / "integration_test_variants.vcf", folder / "v.vcf")
    first, second = (DATA / f"sample{n}_integration_test.bam" for n in (1, 2))
    for bam, copy, index in (
        (first, "s1.bam", "s1.bam.bai"),
        (second, "s2.bam", "s2.bam.bai"),
        (second, "short.bam", "short.bai"),
        (second, "bare.bam", None),
    ):
        shutil.copy(bam, folder / copy)
        if index:
            shutil.copy(f"{bam}.bai", folder / index)
    cram = str(folder / "short.cram")
    pysam.view("-C", "--output-fmt-option", "no_ref=1", "-o", cram, str(second), catch_stdout=False)
    pysam.index(cram, str(folder / "short.crai"))
    # Two samples' rows, one of them twice.
    columns = "Hugo_Symbol Chromosome Start_Position End_Position Reference_Allele"
    columns += " Tumor_Seq_Allele2 Tumor_Sample_Barcode"
    rows = [columns.split()]
    for start, ref, sample in (
        (11187658, "C", "s1"),
        (11190468, "C", "T-s2"),
        (11190676, "A", "s1"),
        (11190676, "A", "T-s2"),
        (11187658, "C", "s1"),
    ):
        rows.append(["G", "1", str(start), str(start), ref, "T", sample])
    (folder / "v.maf").write_text("".join("\t".join(row) + "\n" for row in rows))
    gene = 'gene_id "G"; transcript_id "T"; gene_name "G";'
    (folder / "a.gtf").write_text(f"1\tt\texon\t11187000\t11191000\t.\t+\t.\t{gene}\n")
    (folder / "edits.tsv").write_text(
        "Region\tPosition\tRef\tEd\tStrand\nchr1\t11187658\tA\tG\t+\n"
    )


def _in_name_order(text: str) -> str:
    """The merge and the summary take their files in the order the samples finish: sort them."""

    def words(match):
        return " ".join(sorted(re.findall(r"--input \S+|\S+", match[0])))

    text = re.sub(r"--input .+(?= --output )", words, text)
    text = re.sub(r"(?<=--output-dir \. )[^-]\S*( [^-]\S*)+$", words, text)
    return re.sub(r"(?<=BAM types: ).+", lambda m: ", ".join(sorted(m[0].split(", "))), text)


def _commands(script: str) -> list[str]:
    lines = script.replace("\\\n", " ").splitlines()
    return [_in_name_order(" ".join(line.split())) for line in lines if line.startswith("gbcms ")]


def _published(path: Path, folder: Path) -> str:
    name = path.relative_to(folder).as_posix()
    if path.suffix not in (".maf", ".vcf"):
        return name
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    return f"{name}, {len(lines) - (path.suffix == '.maf')} rows"


def _launch(launch: dict, folder: Path) -> dict:
    """Run one launch in its own folder and return what it shows."""
    folder.mkdir()
    inputs = str(folder.parent / "in")
    sheet = "\n".join(["sample,bam,bai,suffix,bam_type,tsb", *launch["samples"]]) + "\n"
    (folder / "samples.csv").write_text(sheet.replace("IN/", f"{inputs}/"))
    # Nextflow prints another format when it finds one of these two, which AI agents set.
    env = {k: v for k, v in os.environ.items() if k not in ("AGENT", "CLAUDECODE")}
    env["PATH"] = f"{Path(sys.executable).parent}{os.pathsep}{env['PATH']}"
    env.update(NXF_OFFLINE="true", NXF_ANSI_LOG="false")
    command = ["nextflow", "run", str(ROOT / "nextflow" / "main.nf"), "-profile", "local"]
    command += ["--input", "samples.csv", "--fasta", f"{inputs}/ref.fa", "--outdir", "out"]
    command += ["--max_cpus", "2", "--max_memory", "4.GB"]
    command += [word.replace("IN/", f"{inputs}/") for word in launch["arguments"].split()]
    with subprocess.Popen(
        command,
        cwd=folder,
        env=env,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    ) as run:
        try:
            printed, _ = run.communicate(timeout=300)
        except subprocess.TimeoutExpired:
            os.killpg(run.pid, signal.SIGKILL)  # and the tasks it started
            raise

    tasks, messages = [], []
    for line in printed.splitlines():
        if started := re.match(r"\[(\w\w/\w+)\] Submitted process > (.+)", line):
            (script,) = (folder / "work").glob(f"{started[1]}*/.command.sh")
            tasks += [f"{started[2]}: {c}" for c in _commands(script.read_text())] or [started[2]]
        elif not re.match(NOT_OURS, line):
            messages.append(re.sub(r"\bv\d+\.\d+\.\d+\b", "v<version>", _in_name_order(line)))
    out = folder / "out"
    files = [p for p in out.rglob("*") if p.is_file() and p.parent.name != "pipeline_info"]
    shown = {
        "exit": run.returncode,
        "tasks": sorted(task.replace(inputs, "IN") for task in tasks),
        "files": sorted(_published(p, out) for p in files),
        "messages": sorted(" ".join(m.replace(inputs, "IN").split()) for m in messages),
    }
    summary = out / "gbcms" / "pipeline_summary.tsv"
    if summary.exists():
        shown["summary"] = [line.split("\t") for line in summary.read_text().splitlines()]
    return shown


@pytest.fixture(scope="module")
def shown(tmp_path_factory):
    """Starts every launch, four at a time; `shown(name)` waits for one."""
    folder = tmp_path_factory.mktemp("launches")
    (folder / "in").mkdir()
    _write_inputs(folder / "in")
    with ThreadPoolExecutor(4) as pool:
        started = {
            name: pool.submit(_launch, launch, folder / name.replace(" ", "_"))
            for name, launch in LAUNCHES.items()
        }
        yield lambda name: started[name].result()


def _expected(launch: dict) -> dict:
    tasks = [t.replace("DNA_DEFAULTS", DNA_DEFAULTS) for t in launch.get("tasks", [])]
    lines = {key: sorted(launch.get(key, "").splitlines()) for key in ("files", "messages")}
    summary = {"summary": launch["summary"]} if "summary" in launch else {}
    return {"exit": launch["exit"], "tasks": sorted(tasks), **lines, **summary}


@pytest.mark.parametrize("name", GROUPS["counting"])
def test_a_count_gets_every_parameter_and_publishes_its_files(shown, name):
    assert shown(name) == _expected(LAUNCHES[name])


@pytest.mark.parametrize("name", GROUPS["before and after"])
def test_the_steps_around_the_count_take_the_right_samples_and_files(shown, name):
    assert shown(name) == _expected(LAUNCHES[name])


@pytest.mark.parametrize("name", GROUPS["refused"])
def test_a_wrong_launch_stops_before_any_count_and_says_why(shown, name):
    assert shown(name) == _expected(LAUNCHES[name])
