"""Re-run selected Step C points and reconstruct the Friedmann residual."""

import csv
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np

from src import homogeneous
from src.solver import solve_full


TOLERANCES = ((1e-8, 1e-10), (1e-9, 1e-11), (1e-10, 1e-12), (1e-11, 1e-13))
PARAMETERS = ("potential", "phi0", "delta_phi", "kappa", "velocity_case", "grid_points")
OUTPUT = Path("data/step_C_constraint_diagnostic")


def select_cases():
    rows = []
    fields = (*PARAMETERS, "label", "n_inf", "max_constraint_error")
    data = Path("data")
    archived = sorted((data / "old_tol_1e-8").glob("scan_full_*.npz"))
    for path in archived or sorted(data.glob("scan_full_*.npz")):
        with np.load(path, allow_pickle=False) as chunk:
            rows.extend(dict(zip(fields, values)) for values in zip(*(chunk[key] for key in fields)))

    flagged = [row for row in rows if row["label"] == "numerical_problem"]
    coordinates = np.array([(row["phi0"], row["delta_phi"]) for row in flagged])
    coordinates = (coordinates - coordinates.min(axis=0)) / np.ptp(coordinates, axis=0)
    errors = [row["max_constraint_error"] for row in flagged]
    chosen = [int(np.argmin(errors)), int(np.argmax(errors))]
    while len(chosen) < 8:
        distances = np.linalg.norm(coordinates[:, None] - coordinates[chosen], axis=2)
        chosen.append(int(np.argmax(distances.min(axis=1))))

    # Use high-amplitude controls at distinct mean fields, including a success.
    valid = sorted(
        (row for row in rows if row["label"] != "numerical_problem"),
        key=lambda row: (-row["delta_phi"], row["phi0"]),
    )
    controls = [next(row for row in valid if row["label"] == "success")]
    for row in valid:
        if row["phi0"] not in {control["phi0"] for control in controls}:
            controls.append(row)
        if len(controls) == 4:
            break

    flagged_names = ("F1_min", "F2_max", "F3", "F4", "F5", "F6", "F7", "F8")
    return dict(zip(flagged_names, (flagged[i] for i in chosen))) | {
        f"U{i}": row for i, row in enumerate(controls, start=1)
    }


def run_case(parameters, rtol, atol):
    events = []
    solve_ivp = homogeneous.solve_ivp

    def record_events(*args, **kwargs):
        segment = solve_ivp(*args, **kwargs)
        for event, states in zip(kwargs["events"], segment.y_events):
            for state in states:
                events.append((event.__name__, event.direction, state[-1]))
        return segment

    # Observe the existing integrator's terminal events without changing its inputs.
    with patch.object(homogeneous, "solve_ivp", record_events):
        start = perf_counter()
        result = solve_full(**parameters, rtol=rtol, atol=atol)
        elapsed = perf_counter() - start
    return result, elapsed, events


def history(result):
    phi = result.phi.T
    kinetic_at_points = 0.5 * result.phi_dot.T**2
    potential_at_points = homogeneous.POTENTIALS[result.potential](phi)[0]
    modes = np.fft.rfft(phi, axis=-1)
    wave_numbers = result.k * np.arange(modes.shape[-1])
    weights = 2 * wave_numbers**2 / result.grid_points**2
    if result.grid_points % 2 == 0:
        weights[-1] *= 0.5
    gradient = 0.5 * np.sum(weights * np.abs(modes)**2, axis=-1) * np.exp(-2 * result.efolds)
    kinetic = kinetic_at_points.mean(axis=-1)
    potential = potential_at_points.mean(axis=-1)
    density = (kinetic_at_points + potential_at_points).mean(axis=-1) + gradient
    three_h_squared = 3 * result.hubble**2
    signed_residual = three_h_squared - density
    residual = np.abs(signed_residual) / np.maximum(density, np.finfo(float).tiny)
    np.testing.assert_allclose(residual.max(), result.max_constraint_error, atol=1e-12, rtol=0)
    return dict(
        n=result.efolds, phi_min=phi.min(axis=-1), phi_max=phi.max(axis=-1),
        phi_mean=phi.mean(axis=-1), kinetic=kinetic, gradient=gradient, potential_energy=potential,
        density=density, three_h_squared=three_h_squared, acceleration_margin=potential - 2 * kinetic,
        signed_residual=signed_residual, relative_residual=residual,
    )


def snapshot(trace, index):
    return {field: values[index] for field, values in trace.items()}


def write_csv(name, rows):
    path = OUTPUT / name
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(path)


def sweep(cases):
    rows, traces, peaks = [], [], []
    for case, saved in cases.items():
        parameters = {key: saved[key] for key in PARAMETERS}
        for rtol, atol in TOLERANCES:
            result, elapsed, events = run_case(parameters, rtol, atol)
            rows.append(dict(
                case=case, **parameters, saved_label=saved["label"],
                saved_max_constraint_error=saved["max_constraint_error"], saved_n_inf=saved["n_inf"],
                rtol=rtol, atol=atol, max_constraint_error=result.max_constraint_error,
                n_inf=result.n_inf, label=result.label, stop_reason=result.stop_reason,
                n_stop=result.efolds[-1], wall_seconds=elapsed,
            ))
            if (rtol, atol) != TOLERANCES[0]:
                continue
            np.testing.assert_allclose(
                [result.max_constraint_error, result.n_inf],
                [saved["max_constraint_error"], saved["n_inf"]], atol=1e-12, rtol=0,
            )
            if result.label != saved["label"]:
                raise ValueError(f"Baseline label differs from saved run {case}")
            if case not in {"F1_min", "F2_max", "F3"}:
                continue

            trace = history(result)
            peak = int(np.argmax(trace["relative_residual"]))
            inflation_end = next(n for event, direction, n in reversed(events)
                                 if event == "acceleration" and direction == -1)
            end = np.flatnonzero(trace["n"] == inflation_end)[-1]
            phi_sign = np.signbit(trace["phi_mean"][end:peak + 1])
            peaks.append(dict(
                case=case, inflation_end_n=inflation_end, peak_n=trace["n"][peak],
                stop_n=result.efolds[-1], mean_phi_zero_crossings=int(np.count_nonzero(np.diff(phi_sign))),
                inflation_end_relative_residual=trace["relative_residual"][end],
                peak_relative_residual=trace["relative_residual"][peak],
                inflation_end_absolute_residual=abs(trace["signed_residual"][end]),
                peak_absolute_residual=abs(trace["signed_residual"][peak]),
                inflation_end_density=trace["density"][end], peak_density=trace["density"][peak],
            ))
            traces.extend(dict(case=case, **snapshot(trace, i)) for i in range(result.efolds.size))
    write_csv("sweep.csv", rows)
    write_csv("traces.csv", traces)
    write_csv("peaks.csv", peaks)


def starobinsky_corners():
    rows = []
    for velocity_case in ("rest", "moving"):
        parameters = dict(
            potential="starobinsky", phi0=4.0, delta_phi=10.0, kappa=2 * np.pi,
            velocity_case=velocity_case, grid_points=64,
        )
        rtol, atol = TOLERANCES[0]
        result, elapsed, events = run_case(parameters, rtol, atol)
        trace = history(result)
        peak = int(np.argmax(trace["relative_residual"]))
        points = [("initial", 0), ("residual_peak", peak), ("stop", -1)]
        for event, direction, n in events:
            if event == "acceleration":
                index = np.flatnonzero(trace["n"] == n)[-1]
                name = "acceleration_starts" if direction == 1 else "acceleration_ends"
                points.append((name, index))
        for point, index in points:
            rows.append(dict(
                **parameters, point=point, rtol=rtol, atol=atol, n_inf=result.n_inf,
                label=result.label, stop_reason=result.stop_reason, wall_seconds=elapsed,
                **snapshot(trace, index),
            ))
    write_csv("starobinsky.csv", rows)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    sweep(select_cases())
    starobinsky_corners()


if __name__ == "__main__":
    main()
