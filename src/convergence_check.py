"""Compare the full 1D solver at the high-amplitude Step C corners."""

import csv
from pathlib import Path

from src.scan import KAPPA, PHI0_RANGES, SCAN_ATOL, SCAN_RTOL
from src.solver import solve_full


def main():
    path = Path("data/step_C_convergence.csv")
    rows = []
    needs_review = False
    for potential, endpoints in PHI0_RANGES.items():
        for velocity_case in ("rest", "moving"):
            for phi0 in endpoints:
                parameters = dict(
                    potential=potential, phi0=phi0, delta_phi=10.0,
                    kappa=KAPPA, velocity_case=velocity_case, rtol=SCAN_RTOL, atol=SCAN_ATOL,
                )
                coarse, fine = (
                    solve_full(**parameters, grid_points=points) for points in (64, 128)
                )
                difference = abs(coarse.n_inf - fine.n_inf)
                pair_needs_review = difference > 1 or coarse.label != fine.label
                needs_review |= pair_needs_review
                rows.append(dict(
                    **parameters,
                    n_inf_64=coarse.n_inf, label_64=coarse.label,
                    max_constraint_error_64=coarse.max_constraint_error, reason_64=coarse.reason or "",
                    n_inf_128=fine.n_inf, label_128=fine.label,
                    max_constraint_error_128=fine.max_constraint_error, reason_128=fine.reason or "",
                    abs_delta_n_inf=difference, needs_review=pair_needs_review,
                ))
                print(
                    f"{potential} {velocity_case} phi0={phi0}: "
                    f"64 points {coarse.n_inf:.6f} ({coarse.label}), "
                    f"128 points {fine.n_inf:.6f} ({fine.label}), "
                    f"difference {difference:.6g}", flush=True,
                )

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(path)
    if needs_review:
        raise SystemExit("Corner convergence check requires review before the scan.")


if __name__ == "__main__":
    main()
