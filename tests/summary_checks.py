import json
from collections import defaultdict
from math import isfinite

from tests.scan_checks import run_key


CATEGORIES = ("agree", "disagree", "excluded")
R_BINS = ("<0.1", "0.1_to_1", ">1")
KAPPA_EFF_BINS = ("<1", ">1")


def json_value(document, key):
    if not key.startswith("/"):
        return document[key]
    for token in key[1:].split("/"):
        document = document[token.replace("~1", "/").replace("~0", "~")]
    return document


def new_group():
    return {
        "total": dict.fromkeys(CATEGORIES, 0),
        "by_r": {name: dict.fromkeys(CATEGORIES, 0) for name in R_BINS},
        "by_kappa_eff": {name: dict.fromkeys(CATEGORIES, 0) for name in KAPPA_EFF_BINS},
    }


def expected_counts(full_rows, drag_rows, group_key):
    drag_by_key = {run_key(row): row for row in drag_rows}
    groups = defaultdict(new_group)
    for full in full_rows:
        drag = drag_by_key[run_key(full)]
        labels = (full["label"], drag["label"])
        if "numerical_problem" in labels:
            category = "excluded"
        elif labels[0] != labels[1]:
            category = "disagree"
        elif max(full["n_inf"], drag["n_inf"]) >= 90 or abs(full["n_inf"] - drag["n_inf"]) < 2:
            category = "agree"
        else:
            category = "disagree"

        r = (full["kappa"] * full["delta_phi"])**2 / 12
        r_bin = "<0.1" if r < 0.1 else ">1" if r > 1 else "0.1_to_1"
        kappa_eff = full["kappa_eff"]
        if not isfinite(kappa_eff):
            assert category == "excluded", (run_key(full), "missing kappa_eff for a classified pair")
            kappa_bin = "unbinned"
        elif kappa_eff == 1:
            kappa_bin = "unbinned"
        else:
            kappa_bin = "<1" if kappa_eff < 1 else ">1"

        group = groups[group_key(full)]
        group["total"][category] += 1
        group["by_r"][r_bin][category] += 1
        group["by_kappa_eff"].setdefault(kappa_bin, dict.fromkeys(CATEGORIES, 0))[category] += 1
    return groups


def assert_counts(result, expected, location):
    if isinstance(expected, dict):
        assert isinstance(result, dict), location
        assert result.keys() == expected.keys(), (location, result.keys(), expected.keys())
        for key in expected:
            assert_counts(result[key], expected[key], f"{location}/{key}")
    else:
        assert type(result) is int and result == expected, (location, result, expected)


def check_summary(path, full_rows, drag_rows, kappa_names=None):
    assert path.is_file(), path
    summary = json.loads(path.read_text(encoding="utf-8"))

    def group_key(row):
        group = (row["potential"], row["velocity_case"])
        if kappa_names is None:
            return group
        return (kappa_names[row["kappa"]], *group)

    expected = {}
    for key, counts in expected_counts(full_rows, drag_rows, group_key).items():
        parent = expected
        for key_part in key[:-1]:
            parent = parent.setdefault(key_part, {})
        parent[key[-1]] = counts
    assert_counts(summary, expected, str(path))
