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

    def acceleration_margin(state):
        phi, velocity, _, _ = state
        return potential_terms(phi)[0] - velocity**2

    margin = initial_v - phi_dot0**2
    margin_rate = 3 * phi_dot0 * (initial_gradient + 2 * initial_h * phi_dot0)
    accelerating = margin > 0 or (margin == 0 and margin_rate > 0)
    trajectory, n_inf, label, max_error, stop_reason = _integrate_expansion(
        state, rhs, density, acceleration_margin, accelerating,
        sample_efolds=sample_efolds, rtol=rtol, atol=atol,
    )
    phi, phi_dot, hubble, efolds = trajectory
    return HomogeneousResult(n_inf, label, max_error, efolds, phi, phi_dot, hubble, stop_reason)


def _evolved_hubble(state):
    return state[-2]


def _integrate_expansion(
    state, rhs, density, acceleration_margin, accelerating, *,
    sample_efolds, rtol, atol, hubble=_evolved_hubble, constraint_limit=np.inf,
    stop_at_last_sample=False,
):
    """Integrate a model with total e-folds in the last state component."""
    if sample_efolds is not None:
        sample_efolds = np.asarray(sample_efolds, dtype=float)
        if sample_efolds.ndim != 1 or not np.isfinite(sample_efolds).all():
            raise ValueError("sample_efolds must be a finite one-dimensional sequence")
        if (sample_efolds < 0).any():
            raise ValueError("sample_efolds must be nonnegative")
    sample_end = None
    if stop_at_last_sample and sample_efolds is not None and sample_efolds.size:
        sample_end = np.max(sample_efolds)

    def acceleration(_time, state):
        return acceleration_margin(state)

    def low_density(_time, state):
        return density(state) - 0.05

    def zero_hubble(_time, state):
        return hubble(state)

    def total_limit(_time, state):
        return state[-1] - 120

    def inflation_limit(_time, state):
        return state[-1] - (phase_start + 90)

    def sample_limit(_time, state):
        return state[-1] - sample_end

    for event in (
        acceleration, zero_hubble, low_density, total_limit, inflation_limit, sample_limit,
    ):
        event.terminal = True
    zero_hubble.direction = low_density.direction = -1
    total_limit.direction = inflation_limit.direction = sample_limit.direction = 1

    phase_start = 0.0 if accelerating else None
    phase_ended = False
    n_inf = 0.0
    time = 0.0
    # A finite integration budget lets a stalled run return a diagnostic.
    time_limit = 1000.0
    finite_initial_state = np.isfinite(state).all() and np.isfinite(hubble(state))
    stop_reason = "zero_hubble" if finite_initial_state else "nonfinite"
    max_constraint_error = 0.0 if finite_initial_state else np.nan
    trajectory = [state[:, None]]
    samples = None
    if sample_efolds is not None:
        samples = np.full((state.size, len(sample_efolds)), np.nan)
        samples[-1] = sample_efolds
        samples[:, sample_efolds == 0] = state[:, None]

    while finite_initial_state and hubble(state) > 0:
        events = [zero_hubble, total_limit]
        if sample_end is not None:
            events.append(sample_limit)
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
        residual = np.abs(3 * hubble(segment.y)**2 - energy)
        error = np.max(residual / np.maximum(energy, np.finfo(float).tiny))
        max_constraint_error = np.maximum(max_constraint_error, error)
        triggered = next(
            (event for event, roots in zip(events, segment.t_events) if roots.size), None
        )

        if samples is None:
            trajectory.append(segment.y[:, 1:])
        else:
            inside = (sample_efolds > state[-1]) & (sample_efolds <= segment.y[-1, -1])
            for index in np.flatnonzero(inside):
                requested = sample_efolds[index]
                sample_time = brentq(
                    lambda t: segment.sol(t)[-1] - requested, time, segment.t[-1]
                )
                samples[:-1, index] = segment.sol(sample_time)[:-1]
            if triggered is sample_limit:
                samples[:-1, sample_efolds == sample_end] = segment.y[:-1, -1, None]

        time = segment.t[-1]
        state = segment.y[:, -1]
        if not np.isfinite(segment.y).all() or not np.isfinite(max_constraint_error):
            stop_reason = "nonfinite"
            break
        if not segment.success:
            stop_reason = "solver_failure"
            break
        if max_constraint_error > constraint_limit:
            if phase_start is not None:
                duration = state[-1] - phase_start
                if duration >= 1:
                    n_inf = 90.0 if triggered is inflation_limit else duration
            stop_reason = "constraint_violation"
            break

        if triggered is acceleration:
            if phase_start is None:
                phase_start = state[-1]
            else:
                duration = state[-1] - phase_start
                if duration >= 1:
                    n_inf = duration
                phase_start = None
                phase_ended = True
            continue
        if triggered is inflation_limit:
            n_inf = 90.0
        elif phase_start is not None:
            duration = state[-1] - phase_start
            if duration >= 1:
                n_inf = duration
        stop_reason = "step_limit" if triggered is None else triggered.__name__
        break

    label = "success" if n_inf >= 60 else "failure"
    if stop_reason in {"solver_failure", "nonfinite", "step_limit", "constraint_violation"}:
        label = "numerical_problem"
    states = samples if samples is not None else np.hstack(trajectory)
    return states, n_inf, label, max_constraint_error, stop_reason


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
