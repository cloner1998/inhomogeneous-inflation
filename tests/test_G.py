import json
from math import isclose, isfinite
from pathlib import Path
import re
import warnings

import numpy as np
import pytest

from tests.summary_checks import json_value


SECTIONS = {
    "question and motivation",
    "background and proposed solutions",
    "models and method",
    "results",
    "limitations",
    "what remains open",
}
FIGURES = (
    "fig1_phase_space.png",
    "fig2_efold_maps.png",
    "fig3_drag_vs_full.png",
    "fig4_kappa_check.png",
)
# Model parameters, thresholds, and reference values stated in PLAN.md.
PLAN_CONSTANTS = {
    -4, 0, 0.05, 0.4, 0.5, 1, 2, 3, 4, 5, 5.45, 6, 9, 10, 12, 15.6,
    20, 24, 40, 60, 64, 90, 120, 128, 1e-5, 1e-8, 1e-10,
}
RELATIVE_TOLERANCE = 1e-6
NUMBER_LITERAL = re.compile(r"(?<![\w.])[+−-]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+−-]?\d+)?(?!\w|\.\d)")


def find_report():
    for path in sorted(Path("report").rglob("*.md")):
        headings = {
            line.strip("# ").casefold()
            for line in path.read_text(encoding="utf-8").splitlines()
            if line.startswith("#")
        }
        if SECTIONS <= headings:
            return path
    pytest.fail("No Markdown file under report/ contains all required Step G sections")


def test_report_contains_required_sections():
    find_report()


def test_report_inputs_exist():
    for filename in FIGURES:
        assert (Path("figures") / filename).is_file(), filename
    assert Path("report/numbers.txt").is_file()


def saved_number(path, key):
    assert path.is_file(), path
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as archive:
            assert key in archive.files, (path, key)
            value = archive[key]
            assert value.size == 1 and value.dtype.kind in "iuf", (path, key, "expected one real number")
            return float(value.item())

    assert path.suffix == ".json", (path, "expected .npz or .json data")
    document = json.loads(path.read_text(encoding="utf-8"))
    try:
        value = json_value(document, key)
    except (KeyError, TypeError):
        pytest.fail(f"{path} has no provenance key {key!r}")
    assert type(value) in {int, float}, (path, key, "expected one real number")
    return value


@pytest.fixture(scope="module")
def manifest_numbers():
    manifest = Path("report/numbers.txt")
    assert manifest.is_file(), manifest
    entries = {}
    for line_no, line in enumerate(manifest.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        parts = [part.strip() for part in line.split("|")]
        location = f"{manifest}:{line_no}"
        assert len(parts) == 5 and all(parts), location
        name, text_value, script, filename, key = parts
        assert name not in entries, (location, "duplicate name", name)
        value = float(text_value)
        assert isfinite(value), location
        entries[name] = (value, Path(script), Path(filename), key, location)
    return entries


def test_report_number_provenance(manifest_numbers):
    for value, script, filename, key, location in manifest_numbers.values():
        assert script.is_file(), (location, script)
        reference = saved_number(filename, key)
        assert isfinite(reference), location
        assert abs(value - reference) <= RELATIVE_TOLERANCE * abs(reference), (location, value, reference)


def test_report_warns_about_unlisted_numbers(manifest_numbers):
    report_path = find_report()
    text = report_path.read_text(encoding="utf-8")
    text = re.sub(r"\]\([^\n)]*\)", "]", text)
    text = re.sub(r"(?:arXiv:\s*)\d{4}\.\d{4,5}\b", "", text, flags=re.IGNORECASE)
    unlisted = set()
    recorded_values = [value for value, *_ in manifest_numbers.values()]
    for match in NUMBER_LITERAL.finditer(text):
        literal = match.group()
        value = float(literal.replace("−", "-"))
        if value in PLAN_CONSTANTS:
            continue
        if not any(isclose(value, recorded, rel_tol=RELATIVE_TOLERANCE) for recorded in recorded_values):
            unlisted.add(literal)
    if unlisted:
        warnings.warn(f"{report_path}: numbers missing from report/numbers.txt: {', '.join(sorted(unlisted))}", stacklevel=2)
