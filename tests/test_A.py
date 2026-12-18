from math import exp, expm1, sqrt
from pathlib import Path

import numpy as np
import pytest


REFERENCE_POINTS = [("quadratic", 15.6), ("starobinsky", 5.45)]


def potential_and_gradient(potential, phi):
    if potential == "quadratic":
        return phi**2 / 2, phi
    alpha = sqrt(2 / 3)
    plateau = -expm1(-alpha * phi)
    return plateau**2, 2 * alpha * plateau * exp(-alpha * phi)


@pytest.mark.parametrize("potential, estimate", REFERENCE_POINTS)
def test_rest_threshold(potential, estimate):
    from src.homogeneous import find_rest_threshold

    threshold = find_rest_threshold(potential=potential, target_n_inf=60)
    assert abs(threshold - estimate) / estimate <= 0.05


@pytest.mark.parametrize("potential, phi0", REFERENCE_POINTS)
@pytest.mark.parametrize("velocity_fraction", [0, -0.5, -1])
def test_slow_roll_attractor(potential, phi0, velocity_fraction):
    from src.homogeneous import solve_homogeneous

    initial_v, _ = potential_and_gradient(potential, phi0)
    samples = [3.0]
    result = solve_homogeneous(
        potential=potential,
        phi0=phi0,
        phi_dot0=velocity_fraction * sqrt(2 * initial_v),
        sample_efolds=samples,
    )
    assert result.label != "numerical_problem"
    np.testing.assert_array_equal(result.efolds, samples)
    final_phi, = result.phi
    final_velocity, = result.phi_dot
    final_v, final_gradient = potential_and_gradient(potential, final_phi)
    slow_roll_velocity = -final_gradient / (3 * sqrt(final_v / 3))
    assert abs(final_velocity - slow_roll_velocity) <= 0.05 * abs(slow_roll_velocity)


def test_phase_space_outputs_exist():
    assert Path("data/step_A.npz").is_file()
    assert Path("figures/fig1_phase_space.png").is_file()
