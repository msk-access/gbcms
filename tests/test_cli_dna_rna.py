"""
Tests for gbcms CLI commands (dna, rna, normalize).

Verifies that:
- dna and rna commands exist and show help
- run command was removed in v4.1.0 (deprecated in v4.0.0)
- RNA-specific options are not accepted by dna command
- CLI correctly routes to the right Pipeline mode
- --strandedness and --library-type reach the counts

Note: Option presence is verified via Click's registered params rather than
parsing help text, because Typer/Rich truncates the rendered options list
in CI environments (no real TTY), hiding options in the middle.
"""

import click
import pytest
import rna_fixtures as rna
from helpers import make_read
from typer.main import get_command
from typer.testing import CliRunner

from gbcms.cli import app

runner = CliRunner()

# Resolve Typer app → Click Group once for param introspection.
# Cast to click.Group so mypy knows .commands is available —
# get_command() returns BaseCommand which doesn't declare .commands,
# but Typer always maps a multi-command app to a Group at runtime.
_click_app: click.Group = get_command(app)  # type: ignore[assignment]


def _get_param_names(command_name: str) -> set[str]:
    """Return the set of CLI parameter names for a subcommand."""
    # p.name is str | None per Click stubs; filter None (unnamed params don't occur in practice)
    return {p.name for p in _click_app.commands[command_name].params if p.name is not None}


# ── Command Existence ─────────────────────────────────────────────────────


def test_dna_command_help():
    """'gbcms dna --help' exits 0 and shows DNA-specific help."""
    result = runner.invoke(app, ["dna", "--help"])
    assert result.exit_code == 0, f"Exit code {result.exit_code}: {result.output}"
    assert "dna" in result.output.lower() or "variant" in result.output.lower()
    # DNA should have --mfsd (checked via Click params, not rendered help)
    assert "mfsd" in _get_param_names("dna")


def test_rna_command_help():
    """'gbcms rna --help' exits 0 and shows RNA-specific options."""
    result = runner.invoke(app, ["rna", "--help"])
    assert result.exit_code == 0, f"Exit code {result.exit_code}: {result.output}"
    # Checked via Click params to avoid Typer/Rich help truncation in CI
    rna_params = _get_param_names("rna")
    assert "rna_editing_db" in rna_params
    assert "enforce_strandedness" in rna_params


def test_run_command_removed():
    """'gbcms run' was removed in v4.1.0 (deprecated since v4.0.0)."""
    assert (
        "run" not in _click_app.commands
    ), "'gbcms run' should have been removed in v4.1.0 — found it still registered"


# ── Option Isolation ──────────────────────────────────────────────────────


def test_dna_does_not_have_rna_options():
    """DNA command should NOT accept --rna-editing-db."""
    dna_params = _get_param_names("dna")
    assert "rna_editing_db" not in dna_params
    assert "enforce_strandedness" not in dna_params


def test_rna_does_not_have_dna_options():
    """RNA command should NOT accept --mfsd (DNA-only mFSD feature)."""
    rna_params = _get_param_names("rna")
    assert "mfsd" not in rna_params


# ── Error Handling ────────────────────────────────────────────────────────


def test_dna_rejects_unknown_option():
    """Invalid options produce a non-zero exit code."""
    result = runner.invoke(app, ["dna", "--nonexistent-flag"])
    assert result.exit_code != 0


def test_threads_budget_rejects_zero():
    """`--threads` is a hard budget (min=1): 0 is rejected loudly, never silently
    coerced to rayon's all-cores default. Guards oversubscription under Nextflow
    fan-out (N concurrent processes)."""
    for cmd in ("dna", "rna"):
        result = runner.invoke(app, [cmd, "--threads", "0"])
        assert result.exit_code != 0
        assert "threads" in result.output.lower()


def test_rna_requires_variants():
    """RNA command without --variants should fail."""
    result = runner.invoke(app, ["rna", "--fasta", "/tmp/fake.fa", "--output-dir", "/tmp"])
    assert result.exit_code != 0


# ── v5.0.0: Library Type + GTF Option Isolation ─────────────────────────


def test_rna_has_library_type_option():
    """RNA command has --library-type option."""
    rna_params = _get_param_names("rna")
    assert "library_type" in rna_params


def test_rna_has_gtf_option():
    """RNA command has --gtf option."""
    rna_params = _get_param_names("rna")
    assert "gtf" in rna_params


def test_dna_lacks_library_type_option():
    """DNA command should NOT have --library-type (RNA-only)."""
    dna_params = _get_param_names("dna")
    assert "library_type" not in dna_params


def test_dna_lacks_gtf_option():
    """DNA command should NOT have --gtf (RNA-only)."""
    dna_params = _get_param_names("dna")
    assert "gtf" not in dna_params


# ── RNA options reach the counts ────────────────────────────────────────


@pytest.mark.parametrize(
    "options, counts",
    [
        ((), (8, 4, 12, 6)),
        (("--strandedness", "forward"), (6, 2, 8, 4)),
        (("--strandedness", "unstranded"), (14, 6, 20, 10)),
        (("--library-type", "amplicon"), (14, 6, 20, 20)),
    ],
    ids=["defaults", "forward", "unstranded", "amplicon"],
)
def test_an_rna_library_option_reaches_the_counts(tmp_path, options, counts):
    """REF, ALT, depth and fragments of one SNV on a '+' gene. Each fragment is a read pair
    with both reads over it: 4 REF and 2 ALT sense to the gene under the default dUTP
    protocol, 3 REF and 1 ALT antisense. An option lost on its way gives the defaults."""
    snv, ref = 200, rna.mk_ref()
    alt = "A" if ref[snv] != "A" else "C"
    start = snv - 50
    first, second, reverse = 0x1 | 0x40, 0x1 | 0x80, 0x10
    reads = []
    for name, base, pairs, flags in (
        ("sense_ref", ref[snv], 4, (first | reverse, second)),
        ("sense_alt", alt, 2, (first | reverse, second)),
        ("anti_ref", ref[snv], 3, (first, second | reverse)),
        ("anti_alt", alt, 1, (first, second | reverse)),
    ):
        seq = ref[start:snv] + base + ref[snv + 1 : start + rna.READ_LEN]
        reads += [
            make_read(f"{name}{i}", seq, start, ((0, rna.READ_LEN),), flag=flag)
            for i in range(pairs)
            for flag in flags
        ]
    (row,) = rna.run_rna(
        tmp_path,
        rna.write_vcf(tmp_path, [(snv + 1, ref[snv], alt)]),
        rna.write_bam(tmp_path, ref, reads),
        rna.write_fasta(tmp_path, ref),
        rna.write_gtf(tmp_path),
        extra=options,
    )
    names = ("ref_count", "alt_count", "total_count", "total_count_fragment")
    assert tuple(int(row[c]) for c in names) == counts
