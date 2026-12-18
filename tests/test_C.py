from pathlib import Path

from tests.scan_checks import MAIN_GRID_SIZES, MAIN_KAPPAS, check_grid, check_numerical_problems, load_scan


def test_full_scan_covers_all_grid_points():
    check_grid(load_scan("scan_full_*.npz"), MAIN_KAPPAS, MAIN_GRID_SIZES)


def test_full_scan_numerical_problems_are_accounted_for():
    check_numerical_problems(load_scan("scan_full_*.npz"), "full")


def test_main_efold_map_exists():
    assert Path("figures/fig2_efold_maps.png").is_file()
