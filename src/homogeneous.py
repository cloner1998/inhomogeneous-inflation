"""Homogeneous scalar-field evolution in a flat, expanding universe."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


@dataclass
class HomogeneousResult:
    n_inf: float
    label: str
    max_constraint_error: float
    efolds: np.ndarray
    phi: np.ndarray
    phi_dot: np.ndarray
    hubble: np.ndarray
    stop_reason: str


def quadratic(phi):
    return phi**2 / 2, phi


def starobinsky(phi):
    alpha = np.sqrt(2 / 3)
    plateau = -np.expm1(-alpha * phi)
    return plateau**2, 2 * alpha * plateau * np.exp(-alpha * phi)


POTENTIALS = {"quadratic": quadratic, "starobinsky": starobinsky}
RTOL = 1e-8
ATOL = 1e-10


def solve_homogeneous(
    potential, phi0, phi_dot0=0.0, *, sample_efolds=None, rtol=RTOL, atol=ATOL
):
    """Evolve (field, physical velocity, H, total e-folds) in units of 1/H0.

    With no sampling grid, return the accepted integration points. With a
    grid, return dense-output samples at the requested total e-folds and
    mark samples beyond the stopping point with NaNs.
    """
    try:
        potential_terms = POTENTIALS[potential]
    except KeyError:
        raise ValueError(f"Unknown potential: {potential!r}") from None
    if not np.isfinite([phi0, phi_dot0]).all():
        raise ValueError("Initial field and velocity must be finite")
    if sample_efolds is not None:
        sample_efolds = np.asarray(sample_efolds, dtype=float)
        if sample_efolds.ndim != 1 or not np.isfinite(sample_efolds).all():
            raise ValueError("sample_efolds must be a finite one-dimensional sequence")
        if (sample_efolds < 0).any():
            raise ValueError("sample_efolds must be nonnegative")

    def density(state):
        phi, velocity, _, _ = state
        return velocity**2 / 2 + potential_terms(phi)[0]

    initial_v, initial_gradient = potential_terms(phi0)
    initial_h = np.sqrt((phi_dot0**2 / 2 + initial_v) / 3)
    time_scale = np.sqrt(initial_v / 3) or initial_h
    state = np.array([phi0, phi_dot0, initial_h, 0.0])
    if not np.isfinite(state).all():
        raise ValueError("Initial conditions must have finite energy density")

    def rhs(_time, state):
        phi, velocity, hubble, _ = state
        gradient = potential_terms(phi)[1]
        return np.array(
            [velocity, -3 * hubble * velocity - gradient, -velocity**2 / 2, hubble]
        ) / time_scale

    def acceleration(_time, state):
        phi, velocity, _, _ = state
        return potential_terms(phi)[0] - velocity**2

    def low_density(_time, state):
        return density(state) - 0.05

    def zero_hubble(_time, state):
        return state[2]

    def total_limit(_time, state):
        return state[3] - 120

    def inflation_limit(_time, state):
        return state[3] - (phase_start + 90)

    for event in (acceleration, zero_hubble, low_density, total_limit, inflation_limit):
        event.terminal = True
    zero_hubble.direction = low_density.direction = -1
    total_limit.direction = inflation_limit.direction = 1

    margin = initial_v - phi_dot0**2
    margin_rate = 3 * phi_dot0 * (initial_gradient + 2 * initial_h * phi_dot0)
    accelerating = margin > 0 or (margin == 0 and margin_rate > 0)
    phase_start = 0.0 if accelerating else None
    phase_ended = False
    n_inf = 0.0
    time = 0.0
    # A finite integration budget lets a stalled run return a diagnostic.
    time_limit = 1000.0
    stop_reason = "zero_hubble"
    max_constraint_error = 0.0
    trajectory = [state[:, None]]
    samples = None
    if sample_efolds is not None:
        samples = np.full((4, len(sample_efolds)), np.nan)
        samples[3] = sample_efolds
        samples[:, sample_efolds == 0] = state[:, None]

    while state[2] > 0:
        events = [zero_hubble, total_limit]
        after_acceleration = n_inf >= 1 or (phase_ended and phase_start is None)
        if after_acceleration:
            if density(state) <= 0.05:
                stop_reason = "low_density"
                break
            events.append(low_density)
        if n_inf < 1:
            acceleration.direction = 1 if phase_start is None else -1
            events.append(acceleration)
            if phase_start is not None:
                events.append(inflation_limit)

        segment = solve_ivp(
            rhs, (time, time_limit), state, method="DOP853", rtol=rtol, atol=atol,
            events=events, dense_output=samples is not None,
        )
        energy = density(segment.y)
        residual = np.abs(3 * segment.y[2]**2 - energy)
        error = np.max(residual / np.maximum(energy, np.finfo(float).tiny))
        max_constraint_error = np.maximum(max_constraint_error, error)

        if samples is None:
            trajectory.append(segment.y[:, 1:])
        else:
            inside = (sample_efolds > state[3]) & (sample_efolds <= segment.y[3, -1])
            for index in np.flatnonzero(inside):
                requested = sample_efolds[index]
                sample_time = brentq(
                    lambda t: segment.sol(t)[3] - requested, time, segment.t[-1]
                )
                samples[:3, index] = segment.sol(sample_time)[:3]

        time = segment.t[-1]
        state = segment.y[:, -1]
        if not segment.success:
            stop_reason = "solver_failure"
            break
        if not np.isfinite(max_constraint_error):
            stop_reason = "nonfinite"
            break

        triggered = next(
            (event for event, roots in zip(events, segment.t_events) if roots.size), None
        )
        if triggered is acceleration:
            if phase_start is None:
                phase_start = state[3]
            else:
                duration = state[3] - phase_start
                if duration >= 1:
                    n_inf = duration
                phase_start = None
                phase_ended = True
            continue
        if triggered is inflation_limit:
            n_inf = 90.0
        elif phase_start is not None:
            duration = state[3] - phase_start
            if duration >= 1:
                n_inf = duration
        stop_reason = "step_limit" if triggered is None else triggered.__name__
        break

    label = "success" if n_inf >= 60 else "failure"
    if stop_reason in {"solver_failure", "nonfinite", "step_limit"}:
        label = "numerical_problem"
    phi, phi_dot, hubble, efolds = samples if samples is not None else np.hstack(trajectory)
    return HomogeneousResult(
        n_inf, label, max_constraint_error, efolds, phi, phi_dot, hubble, stop_reason
    )


def find_rest_threshold(potential, target_n_inf=60.0, *, trials=None):
    """Return the positive initial field needed to reach the target from rest.

    If supplied, trials receives the initial field and result for each solve.
    """
    if not 0 < target_n_inf <= 90:
        raise ValueError("target_n_inf must be positive and at most 90")

    def meets_target(phi0):
        result = solve_homogeneous(potential, phi0)
        if trials is not None:
            trials.append((phi0, result))
        if result.label == "numerical_problem":
            raise RuntimeError(f"{potential}, phi0={phi0:g}: {result.stop_reason}")
        return result.n_inf >= target_n_inf

    lower, upper = 0.0, 1.0
    while not meets_target(upper):
        lower, upper = upper, 2 * upper
    while upper - lower > 1e-7:
        middle = (lower + upper) / 2
        if meets_target(middle):
            upper = middle
        else:
            lower = middle
    return upper
