from collections import defaultdict
from itertools import groupby
import json
from pathlib import Path
import re

import pytest

from tests.summary_checks import json_value


TRENDS = (
    "Large-field inflation tolerates large gradients",
    "Sub-Hubble inhomogeneity dilutes before inflation",
    "Starobinsky inflation starts despite sub-Hubble and Hubble-sized fluctuations",
    "Hubble drag explains the change in e-folds",
)
STATUSES = {"reproduced", "not reproduced", "not comparable"}
HEADER = ["trend", "status", "evidence", "paper"]


def literature_rows():
    for path in sorted(Path("report").rglob("*.md")):
        lines = path.read_text(encoding="utf-8").splitlines()
        for is_table, block in groupby(lines, key=lambda line: "|" in line):
            if not is_table:
                continue
            table = ([cell.strip() for cell in line.strip().strip("|").split("|")] for line in block)
            if [cell.casefold() for cell in next(table)] != HEADER:
                continue
            rows = defaultdict(list)
            for cells in table:
                if cells[0] in TRENDS:
                    rows[cells[0]].append(cells)
            if rows.keys() >= set(TRENDS):
                return path, rows

    pytest.fail("No Step F table with Trend, Status, Evidence, and Paper columns contains all four trends")


def check_evidence(evidence):
    tokens = evidence.split()
    assert len(tokens) == 2, evidence
    figure, reference = tokens
    assert Path(figure).name == figure and figure.endswith(".png"), evidence
    assert (Path("figures") / figure).is_file(), figure
    filename, separator, key = reference.partition("#")
    assert filename in {"summary_D.json", "summary_E.json"} and separator and key, evidence
    path = Path("data") / filename
    assert path.is_file(), path
    summary = json.loads(path.read_text(encoding="utf-8"))
    try:
        json_value(summary, key)
    except (KeyError, TypeError):
        pytest.fail(f"{path} has no evidence key {key!r}")


def test_literature_comparison_has_status_evidence_and_paper_for_each_trend():
    plan = Path("PLAN.md").read_text(encoding="utf-8")
    prior_work = plan.split("## 3. Prior work", 1)[1].split("## 4.", 1)[0]
    arxiv_ids = set(re.findall(r"arXiv:\s*(\d{4}\.\d{4,5})\b", prior_work, flags=re.IGNORECASE))
    path, rows = literature_rows()
    for trend, entries in rows.items():
        assert len(entries) == 1, (path, trend, entries)
        cells, = entries
        assert len(cells) == 4, (path, trend, cells)
        _, status, evidence, paper = cells
        assert status.casefold() in STATUSES, (path, trend, status)
        check_evidence(evidence)
        assert re.sub(r"^arxiv:\s*", "", paper, flags=re.IGNORECASE) in arxiv_ids, (path, trend, paper)
