"""A field is read directly, never by its name with a silent default.

`getattr(counts, "tied_wiht", "")` and `hasattr(reader, "close")` hide a wrong name: the read
gives the default, mypy accepts it, and no test need fail. An option read that way counts with
its default. Read the field on an object with a known type instead (`counts.tied_with`): mypy
then checks the name. `getattr` without a default stays allowed, because a wrong name raises.
"""

import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "gbcms"

# The places that were there before this rule. Take a line out when its place is cleaned up;
# add none.
OLD_PLACES: dict[str, list[str]] = {
    "normalize.py": [
        "hasattr(reader, 'close')",
    ],
    "observations.py": [
        "getattr(config, attr, fallback)",
    ],
    "pipeline.py": [
        "getattr(cfg, 'enforce_strandedness', True)",
        "getattr(cfg, 'gtf', None)",
        "getattr(cfg, 'library_type', 'capture')",
        "getattr(cfg, 'rna_editing_db', None)",
        "getattr(cfg, 'strandedness', 'reverse')",
        "getattr(counts, 'clip_candidates', 0)",
        "getattr(counts, 'fits_listed', '')",
        "getattr(counts, 'indel_shared', '')",
        "getattr(counts, 'mnv_shared', '')",
        "getattr(counts, 'non_discriminating_locus', False)",
        "getattr(counts, 'observed_reads', 0)",
        "getattr(counts, 'possible_minority', '')",
        "getattr(counts, 'splice_skip_excluded', 0)",
        "getattr(counts, 'sw_fallback_reads', 0)",
        "getattr(counts, 'tied_with', '')",
        "getattr(counts, 'unexplained_reads', 0)",
        "getattr(counts, 'unit_count_allele', '')",
        "getattr(counts, 'unit_count_unspanned', '')",
        "getattr(counts, 'untold_windows', False)",
        "getattr(default, 'strandedness', 'reverse')",
        "getattr(self.config, 'enforce_strandedness', False)",
        "getattr(self.config, 'gtf', None)",
        "getattr(self.config, 'gtf', None)",
        "getattr(self.config, 'gtf', None)",
        "getattr(self.config, 'library_type', 'capture')",
        "getattr(self.config, 'rna_editing_db', None)",
        "getattr(self.config, 'strandedness', 'reverse')",
        "hasattr(reader, 'close')",
    ],
}


def _reads_by_name(source: str) -> list[str]:
    """Every `getattr` with a default and every `hasattr` in `source`, as written."""
    calls = [node for node in ast.walk(ast.parse(source)) if isinstance(node, ast.Call)]
    return sorted(
        ast.unparse(call)
        for call in calls
        if (name := ast.unparse(call.func).removeprefix("builtins.")) == "hasattr"
        or (name == "getattr" and len(call.args) == 3)
    )


def test_no_new_field_is_read_by_its_name_with_a_silent_default():
    bad = 'x = getattr(counts, "tied_wiht", "")\ny = builtins.hasattr(reader, "close")\n'
    assert len(_reads_by_name(bad)) == 2, "the check no longer sees the pattern"
    assert _reads_by_name("x = counts.tied_with\ny = getattr(filters, flag)\n") == []

    places = {
        path.relative_to(SRC).as_posix(): reads
        for path in sorted(SRC.rglob("*.py"))
        if (reads := _reads_by_name(path.read_text(encoding="utf-8")))
    }
    assert places == {path: sorted(reads) for path, reads in OLD_PLACES.items()}, (
        "a field is read by its name with a silent default: read it directly "
        "(.agents/rules/code-quality.md); or an old place is gone: take its line out"
    )
