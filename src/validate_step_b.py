"""Save the Step B acceptance measurements and single-call wall times."""

from math import pi, sqrt
from pathlib import Path
from time import perf_counter

import numpy as np

from src.homogeneous import ATOL, RTOL, solve_homogeneous
from src.solver import CONSTRAINT_LIMIT, solve_drag_only, solve_full


def main():
    rows = []

    def record(case, solve, **parameters):
        start = perf_counter()
        result = solve(**parameters)
        elapsed = perf_counter() - start
        rows.append(dict(
            case=case,
            model=getattr(result, "model", "homogeneous"),
            potential=parameters["potential"],
            phi0=parameters["phi0"],
            delta_phi=getattr(result, "delta_phi", 0.0),
            kappa=getattr(result, "kappa", np.nan),
            k=getattr(result, "k", np.nan),
            kappa_eff=getattr(result, "kappa_eff", np.nan),
            velocity_case=parameters.get("velocity_case", "rest"),
            grid_points=getattr(result, "grid_points", None) or 0,
            rtol=parameters.get("rtol", RTOL),
            atol=parameters.get("atol", ATOL),
            elapsed_seconds=elapsed,
            n_inf=result.n_inf,
            label=result.label,
            stop_reason=result.stop_reason,
            max_constraint_error=result.max_constraint_error,
        ))
        return result

    # Match the reference fields and variants in tests/test_A.py and test_B.py.
    for potential, phi0 in (("quadratic", 15.6), ("starobinsky", 5.45)):
        reference = dict(potential=potential, phi0=phi0)
        record("reference", solve_homogeneous, **reference)
        kappa = 2 * pi
        run = dict(**reference, delta_phi=sqrt(12) / kappa, kappa=kappa, velocity_case="rest")
        record("baseline", solve_full, **run)
        record("zero_amplitude", solve_full, **(run | {"delta_phi": 0.0}))
        record("small_amplitude", solve_full, **(run | {"delta_phi": 1e-3}))
        record("fine_grid", solve_full, **run, grid_points=128)
        record("tight_tolerances", solve_full, **run, rtol=1e-10, atol=1e-12)
        record("zero_amplitude", solve_drag_only, **(run | {"delta_phi": 0.0}))
        record("baseline", solve_drag_only, **run)

    fit_efolds = np.log(np.geomspace(3, 30, num=200))
    free = record(
        "free_redshift", solve_full, potential="free", phi0=0, delta_phi=2 * sqrt(3) / 20,
        k=1, velocity_case="rest", sample_efolds=np.r_[0.0, fit_efolds],
    )
    free_slope = np.polyfit(fit_efolds, np.log(3 * free.hubble[1:]**2), deg=1)[0]
    path = Path("data/step_B_validation.npz")
    np.savez(
        path, **{key: np.array([row[key] for row in rows]) for key in rows[0]},
        constraint_limit=CONSTRAINT_LIMIT, free_slope=free_slope,
        free_efolds=free.efolds, free_hubble=free.hubble,
    )
    print(path)


if __name__ == "__main__":
    main()
