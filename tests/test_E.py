from math import pi
from pathlib import Path

import pytest

from tests.scan_checks import check_grid, check_numerical_problems, load_scan
from tests.summary_checks import check_summary


@pytest.fixture(scope="module")
def wavelength_rows():
    rows = load_scan("scan_kappa_*.npz", include_model=True)
    assert {row["model"] for row in rows} == {"full", "drag"}
    return {model: [row for row in rows if row["model"] == model] for model in ("full", "drag")}


def test_wavelength_summary_matches_the_rest_grids_and_pair_counts(wavelength_rows):
    kappa_names = {pi: "pi", 4 * pi: "4pi"}
    kappas = tuple(kappa_names)
    grid_sizes = {"rest": 20}
    full_grid = check_grid(wavelength_rows["full"], kappas, grid_sizes)
    drag_grid = check_grid(wavelength_rows["drag"], kappas, grid_sizes)
    assert drag_grid == full_grid
    check_summary(Path("data/summary_E.json"), wavelength_rows["full"], wavelength_rows["drag"], kappa_names)


@pytest.mark.parametrize("model", ["full", "drag"])
def test_wavelength_numerical_problems_are_accounted_for(wavelength_rows, model):
    check_numerical_problems(wavelength_rows[model], f"kappa_{model}")


def test_wavelength_comparison_plot_exists():
    assert Path("figures/fig4_kappa_check.png").is_file()
