from math import pi, sqrt

import numpy as np
import pytest

from tests.test_A import REFERENCE_POINTS


@pytest.fixture(scope="module", params=REFERENCE_POINTS)
def initial_data(request):
    potential, phi0 = request.param
    kappa = 2 * pi
    return {
        "potential": potential,
        "phi0": phi0,
        "delta_phi": sqrt(12) / kappa,
        "kappa": kappa,
        "velocity_case": "rest",
    }


@pytest.fixture(scope="module")
def baseline(initial_data):
    from src.solver import solve_full

    return solve_full(**initial_data, grid_points=64)


@pytest.fixture(scope="module")
def homogeneous(initial_data):
    from src.homogeneous import solve_homogeneous

    return solve_homogeneous(
        potential=initial_data["potential"], phi0=initial_data["phi0"], phi_dot0=0
    )


@pytest.fixture(scope="module")
def full_at_zero_amplitude(initial_data):
    from src.solver import solve_full

    return solve_full(**{**initial_data, "delta_phi": 0}, grid_points=64)


def assert_equivalent(actual, reference, tolerance):
    assert reference.label in {"success", "failure"}
    assert actual.label == reference.label
    assert abs(actual.n_inf - reference.n_inf) < tolerance


def test_full_matches_homogeneous_at_zero_amplitude(full_at_zero_amplitude, homogeneous):
    assert_equivalent(full_at_zero_amplitude, homogeneous, 1e-4)


def test_very_small_amplitude(initial_data, full_at_zero_amplitude):
    from src.solver import solve_full

    perturbed = solve_full(**{**initial_data, "delta_phi": 1e-3}, grid_points=64)
    assert_equivalent(perturbed, full_at_zero_amplitude, 0.1)


def test_free_field_total_energy_redshifts_as_radiation():
    from src.solver import solve_full

    fit_efolds = np.log(np.geomspace(3, 30, num=200))
    samples = np.r_[0.0, fit_efolds]
    result = solve_full(
        potential="free", phi0=0, delta_phi=2 * sqrt(3) / 20, k=1,
        velocity_case="rest", grid_points=64, sample_efolds=samples,
    )
    assert result.label != "numerical_problem"
    np.testing.assert_array_equal(result.efolds, samples)
    hubble = np.asarray(result.hubble)
    assert hubble.shape == samples.shape
    assert hubble[0] == pytest.approx(0.05, rel=1e-14, abs=0)
    assert np.isfinite(hubble).all() and (hubble > 0).all()
    slope, _ = np.polyfit(fit_efolds, np.log(3 * hubble[1:]**2), deg=1)
    assert abs(slope + 4) <= 0.4


def test_constraint_error(baseline):
    assert baseline.label != "numerical_problem"
    assert 0 <= baseline.max_constraint_error < 1e-5


def test_grid_resolution(initial_data, baseline):
    from src.solver import solve_full

    finer = solve_full(**initial_data, grid_points=128)
    assert baseline.label != "numerical_problem"
    assert finer.label != "numerical_problem"
    assert abs(finer.n_inf - baseline.n_inf) < 1


def test_tighter_integration_tolerances(initial_data, baseline):
    from src.solver import solve_full

    tighter = solve_full(**initial_data, grid_points=64, rtol=1e-10, atol=1e-12)
    assert_equivalent(tighter, baseline, 0.1)


def test_drag_matches_homogeneous_at_zero_amplitude(initial_data, homogeneous):
    from src.solver import solve_drag_only

    drag = solve_drag_only(**{**initial_data, "delta_phi": 0})
    assert_equivalent(drag, homogeneous, 1e-6)
