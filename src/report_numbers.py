"""Extract scalar report evidence and compare boundaries using saved runs."""

import json
from math import sqrt

import numpy as np

from src import compare, step_e_analysis
from src.scan import DATA, chunk_path
from src.step_f_analysis import boundary


def quadratic_rest_comparison(summary_f):
    result = {}
    for wavelength in step_e_analysis.WAVELENGTHS:
        group = step_e_analysis.compare_group(wavelength, "quadratic")
        baseline = summary_f["large_field"][wavelength]["boundary_at_0"]
        result[wavelength] = {}
        for amplitude in (5, 10):
            observed_boundary, _ = boundary(group, "full", amplitude)
            implied_boundary = sqrt(baseline**2 - amplitude**2 / 2)
            implied_decrease = baseline - implied_boundary
            observed_decrease = baseline - observed_boundary
            result[wavelength][str(amplitude)] = {
                "boundary_at_0": baseline,
                "implied_boundary": implied_boundary,
                "implied_decrease": implied_decrease,
                "full_boundary": observed_boundary,
                "observed_decrease": observed_decrease,
                "implied_over_observed": implied_decrease / observed_decrease,
            }
    return result


def main_scan_disagreements(quadratic_threshold):
    counts = {}
    near_threshold = {}
    for potential in ("quadratic", "starobinsky"):
        counts[potential] = {}
        for velocity in ("rest", "moving"):
            group = compare.compare_group(potential, velocity)
            category = group["category"]
            counts[potential][velocity] = {
                "label_disagree": int(np.count_nonzero(category == "label_disagree")),
                "efold_only_disagree": int(np.count_nonzero(category == "delta_disagree")),
            }
            if (potential, velocity) == ("quadratic", "rest"):
                phi0 = group["phi0"][:, 0]
                row = int(np.argmin(abs(phi0 - quadratic_threshold)))
                # The two examples on this row in which the full model fails.
                cases = (category[row] == "label_disagree") & (group["full_label"][row] == "failure")
                fields = ("delta_phi", "n_full", "n_drag", "delta_n")
                near_threshold = {
                    "phi0": float(phi0[row]),
                    "cases": {
                        str(case): {key: float(group[key][row, col]) for key in fields}
                        for case, col in enumerate(np.flatnonzero(cases), start=1)
                    },
                }
    return counts, near_threshold


def main():
    summary_f = json.loads((DATA / "summary_F.json").read_text(encoding="utf-8"))
    with np.load(DATA / "step_A.npz", allow_pickle=False) as archive:
        thresholds = dict(zip(archive["threshold_potential"].tolist(), archive["rest_threshold"].tolist()))
    with np.load(DATA / "step_B_validation.npz", allow_pickle=False) as archive:
        validation_max_constraint_error = float(archive["max_constraint_error"].max())
    with np.load(chunk_path("quadratic", "rest", 0, "full"), allow_pickle=False) as chunk:
        scan_tolerances = {key: float(chunk[key][0]) for key in ("rtol", "atol")}
    counts, near_threshold = main_scan_disagreements(thresholds["quadratic"])

    result = {
        "homogeneous_rest_threshold": thresholds,
        "validation_max_constraint_error": validation_max_constraint_error,
        "scan_tolerances": scan_tolerances,
        "quadratic_rest_equal_average_potential": quadratic_rest_comparison(summary_f),
        "main_scan_disagreements": counts,
        "quadratic_rest_near_threshold": near_threshold,
    }
    path = DATA / "report_numbers.json"
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
