from pathlib import Path

import pytest

from tests.scan_checks import MAIN_GRID_SIZES, MAIN_KAPPAS, check_grid, check_numerical_problems, load_scan
from tests.summary_checks import check_summary


def test_drag_summary_matches_the_full_grid_and_pair_counts():
    full_rows = load_scan("scan_full_*.npz")
    drag_rows = load_scan("scan_drag_*.npz")
    full_grid = check_grid(full_rows, MAIN_KAPPAS, MAIN_GRID_SIZES)
    drag_grid = check_grid(drag_rows, MAIN_KAPPAS, MAIN_GRID_SIZES)
    assert drag_grid == full_grid
    check_summary(Path("data/summary_D.json"), full_rows, drag_rows)


def test_drag_scan_numerical_problems_are_accounted_for():
    check_numerical_problems(load_scan("scan_drag_*.npz"), "drag")


@pytest.mark.parametrize(
    "n_full, n_drag, full_label, drag_label, delta, category",
    [
        (61.5, 60, "success", "success", 1.5, "agree"),
        (60, 61.5, "success", "success", -1.5, "agree"),
        (62, 60, "success", "success", 2, "disagree"),
        (60, 62, "success", "success", -2, "disagree"),
        (60, 59, "success", "failure", 1, "disagree"),
        (59, 58, "failure", "failure", 1, "agree"),
        (90, 90, "success", "success", None, "agree"),
        (90, 60, "success", "success", None, "agree"),
        (60, 90, "success", "success", None, "agree"),
        (90, 59, "success", "failure", None, "disagree"),
        (59, 90, "failure", "success", None, "disagree"),
        (float("nan"), 60, "numerical_problem", "success", None, "excluded"),
        (60, float("nan"), "success", "numerical_problem", None, "excluded"),
        (float("nan"), float("nan"), "numerical_problem", "numerical_problem", None, "excluded"),
    ],
)
def test_drag_agreement(n_full, n_drag, full_label, drag_label, delta, category):
    from src.compare import compare_runs

    assert compare_runs(n_full, n_drag, full_label, drag_label) == (delta, category)


def test_drag_disagreement_plot_exists():
    assert Path("figures/fig3_drag_vs_full.png").is_file()
