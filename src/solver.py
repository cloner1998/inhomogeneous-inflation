"""Periodic scalar-field evolution and its homogeneous drag approximation."""

from dataclasses import dataclass

import numpy as np

from src.homogeneous import (
    ATOL, POTENTIALS, RTOL, HomogeneousResult, _integrate_expansion,
)


# Flag runs whose accepted states exceed the Step B relative Friedmann
# residual ceiling, using the matter energy density as the denominator.
CONSTRAINT_LIMIT = 1e-5


@dataclass
class SolverResult(HomogeneousResult):
    model: str
    potential: str
    phi0: float
    delta_phi: float
    kappa: float
    k: float
    velocity_case: str
    kappa_eff: float
    mean_potential: float
    gradient_to_potential: float
    grid_points: int | None
    rtol: float
    atol: float
    reason: str | None


def _free(phi):
    zero = np.zeros_like(phi)
    return zero, zero


def _initial_conditions(potential, phi0, delta_phi, kappa, k, velocity_case):
    terms = _free if potential == "free" else POTENTIALS.get(potential)
    if terms is None:
        raise ValueError(f"Unknown potential: {potential!r}")
    if velocity_case not in {"rest", "moving"}:
        raise ValueError(f"Unknown velocity case: {velocity_case!r}")
    if not np.isfinite([phi0, delta_phi]).all():
        raise ValueError("Initial field and amplitude must be finite")
    if kappa is not None and k is not None:
        raise ValueError("Supply either kappa or k")

    initial_v, _ = terms(np.float64(phi0))
    reference_h = np.sqrt(initial_v / 3)
    velocity = -np.sqrt(2 * initial_v) if velocity_case == "moving" else 0.0
    if k is None:
        kappa = 2 * np.pi if kappa is None else np.float64(kappa)
        if not np.isfinite(kappa) or kappa <= 0:
            raise ValueError("kappa must be positive and finite")
        if reference_h == 0 and delta_phi != 0:
            raise ValueError("An explicit k is required when V(phi0) is zero and delta_phi is nonzero")
        k = kappa * reference_h
    else:
        k = np.float64(k)
        if not np.isfinite(k) or k <= 0:
            raise ValueError("k must be positive and finite")
        kappa = k / reference_h if reference_h > 0 else np.nan
    return terms, reference_h, velocity, kappa, k


def _solve(
    state, rhs, density, margin, initially_accelerating, *, sample_efolds,
    potential, phi0, delta_phi, kappa, k, velocity_case, mean_potential,
    grid_points, rtol, atol, hubble, speed_unit=1.0,
):
    initial_h = hubble(state)
    states, n_inf, label, max_error, stop_reason = _integrate_expansion(
        state, rhs, density, margin, initially_accelerating, hubble=hubble,
        sample_efolds=sample_efolds, rtol=rtol, atol=atol,
        constraint_limit=CONSTRAINT_LIMIT, stop_at_last_sample=potential == "free",
    )
    if stop_reason == "zero_hubble":
        stop_reason = "nonpositive_H"
        label = "numerical_problem"
    if grid_points is None:
        phi, phi_dot = states[:2]
    else:
        phi, phi_dot = states[:grid_points], states[grid_points:2 * grid_points]
    return SolverResult(
        n_inf=n_inf, label=label, max_constraint_error=max_error, efolds=states[-1],
        phi=phi, phi_dot=phi_dot * speed_unit, hubble=hubble(states), stop_reason=stop_reason,
        model="drag" if grid_points is None else "full", potential=potential, phi0=phi0,
        delta_phi=delta_phi, kappa=kappa, k=k, velocity_case=velocity_case,
        kappa_eff=k / initial_h if initial_h > 0 else np.nan,
        mean_potential=mean_potential, gradient_to_potential=np.square(kappa * delta_phi) / 12,
        grid_points=grid_points, rtol=rtol, atol=atol,
        reason=stop_reason if label == "numerical_problem" else None,
    )


@np.errstate(over="ignore", invalid="ignore")
def solve_full(
    potential, phi0, delta_phi, kappa=None, velocity_case="rest", *,
    k=None, grid_points=64, sample_efolds=None, rtol=RTOL, atol=ATOL,
):
    """Evolve one comoving wavelength on a uniform periodic grid.

    With no explicit k, use k = kappa * sqrt(V(phi0)/3), defaulting to
    kappa = 2*pi. Sampled free-field diagnostics end at the last requested
    e-fold unless a standard stop occurs first. Field trajectories have
    shape (grid_points, number_of_outputs).
    """
    if not isinstance(grid_points, (int, np.integer)) or grid_points < 3:
        raise ValueError("grid_points must be an integer of at least 3")
    terms, reference_h, velocity, kappa, k = _initial_conditions(
        potential, phi0, delta_phi, kappa, k, velocity_case,
    )
    phase = 2 * np.pi * np.arange(grid_points) / grid_points
    phi = phi0 + delta_phi * np.cos(phase)
    wave_numbers = k * np.arange(grid_points // 2 + 1)
    wave_number_squared = wave_numbers**2
    # Parseval weights for the derivative of the Fourier interpolant.
    # The Nyquist contribution is single-sided and matches the Laplacian.
    gradient_weights = 2 * wave_number_squared / grid_points**2
    if grid_points % 2 == 0:
        gradient_weights[-1] *= 0.5

    def mean_gradient_squared(modes):
        return np.sum(gradient_weights * np.abs(modes)**2, axis=-1)

    values, gradients = terms(phi)
    mean_potential = np.mean(values)
    initial_gradient_energy = 0.5 * mean_gradient_squared(np.fft.rfft(phi))
    initial_h = np.sqrt((0.5 * velocity**2 + mean_potential + initial_gradient_energy) / 3)
    # In units of 1/time_scale, both rates are dimensionless. This keeps
    # the absolute error scale tied to the initial expansion rate.
    time_scale = reference_h or initial_h or 1.0
    scale_squared = time_scale**2
    state = np.concatenate((
        phi, np.full(grid_points, velocity / time_scale), [initial_h / time_scale, 0.0],
    ))

    def hubble(state):
        return state[-2] * time_scale

    def density(state):
        field = state[:grid_points].T
        speed = state[grid_points:2 * grid_points].T * time_scale
        gradient_squared = mean_gradient_squared(np.fft.rfft(field))
        gradient_energy = 0.5 * gradient_squared * np.exp(-2 * state[-1])
        return np.mean(0.5 * speed**2 + terms(field)[0], axis=-1) + gradient_energy

    def margin(state):
        field = state[:grid_points]
        speed = state[grid_points:2 * grid_points] * time_scale
        return np.mean(terms(field)[0] - speed**2)

    def rhs(_time, state):
        field = state[:grid_points]
        speed = state[grid_points:2 * grid_points]
        expansion, efolds = state[-2:]
        modes = np.fft.rfft(field)
        laplacian = np.fft.irfft(-wave_number_squared * modes, n=grid_points)
        inverse_a_squared = np.exp(-2 * efolds)
        acceleration = (
            (inverse_a_squared * laplacian - terms(field)[1]) / scale_squared - 3 * expansion * speed
        )
        hubble_dot = -0.5 * np.mean(speed**2) - (
            mean_gradient_squared(modes) * inverse_a_squared / (6 * scale_squared)
        )
        return np.concatenate((speed, acceleration, [hubble_dot, expansion]))

    initial_margin = margin(state)
    # Uniform initial velocity makes the spatially averaged Laplacian vanish.
    margin_rate = 3 * velocity * (np.mean(gradients) + 2 * initial_h * velocity)
    accelerating = initial_margin > 0 or (initial_margin == 0 and margin_rate > 0)
    return _solve(
        state, rhs, density, margin, accelerating, sample_efolds=sample_efolds,
        potential=potential, phi0=phi0, delta_phi=delta_phi, kappa=kappa, k=k,
        velocity_case=velocity_case, mean_potential=mean_potential, grid_points=grid_points,
        rtol=rtol, atol=atol, hubble=hubble, speed_unit=time_scale,
    )


@np.errstate(over="ignore", invalid="ignore")
def solve_drag_only(
    potential, phi0, delta_phi, kappa=None, velocity_case="rest", *,
    k=None, sample_efolds=None, rtol=RTOL, atol=ATOL,
):
    """Evolve the homogeneous field with radiation-like gradient energy."""
    terms, reference_h, velocity, kappa, k = _initial_conditions(
        potential, phi0, delta_phi, kappa, k, velocity_case,
    )
    rho_g = np.square(k * delta_phi) / 4

    def density(state):
        field, speed, efolds = state
        return 0.5 * speed**2 + terms(field)[0] + rho_g * np.exp(-4 * efolds)

    def hubble(state):
        return np.sqrt(density(state) / 3)

    def margin(state):
        field, speed, efolds = state
        return terms(field)[0] - speed**2 - rho_g * np.exp(-4 * efolds)

    state = np.array([phi0, velocity, 0.0])
    initial_h = hubble(state)
    time_scale = reference_h or initial_h

    def rhs(_time, state):
        field, speed, _ = state
        expansion = hubble(state)
        return np.array([speed, -3 * expansion * speed - terms(field)[1], expansion]) / time_scale

    mean_potential, gradient = terms(state[0])
    initial_margin = margin(state)
    margin_rate = 3 * velocity * (gradient + 2 * initial_h * velocity) + 4 * initial_h * rho_g
    accelerating = initial_margin > 0 or (initial_margin == 0 and margin_rate > 0)
    return _solve(
        state, rhs, density, margin, accelerating, sample_efolds=sample_efolds,
        potential=potential, phi0=phi0, delta_phi=delta_phi, kappa=kappa, k=k,
        velocity_case=velocity_case, mean_potential=mean_potential, grid_points=None,
        rtol=rtol, atol=atol, hubble=hubble,
    )
