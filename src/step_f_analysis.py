"""Compute Step F evidence from the saved Step C, D, and E scans."""

import json

import numpy as np

from src import compare, step_e_analysis
from src.scan import DATA


REQUESTED_AMPLITUDES = (0, 1, 2, 3, 4, 5, 10)
BOUNDARY_AGREEMENT = 0.1
ABOVE_BOUNDARY_MARGIN = 0.05


def boundary(group, model, amplitude):
    crossings, profile = compare.boundary_locations(group, model, amplitude)
    if len(crossings) > 1:
        raise ValueError(f"Multiple {model} crossings at delta_phi={amplitude}: {crossings}")
    return (float(crossings[0]) if crossings else None), profile


def sampled_boundaries(group, model):
    return {float(a): boundary(group, model, a)[0] for a in group["delta_phi"][0]}


def largest_shift(boundaries):
    origin = boundaries[0]
    shifts = {a: phi0 - origin for a, phi0 in boundaries.items() if phi0 is not None}
    amplitude = max(shifts, key=lambda a: abs(shifts[a]))
    return {"delta_phi": amplitude, "shift": shifts[amplitude]}


def count_above(group, cutoff):
    above = group["phi0"] > cutoff
    success = group["full_label"] == "success"
    return int(above.sum()), int((above & success).sum())


def large_field(group):
    boundaries = sampled_boundaries(group, "full")
    amplitude = max(boundaries, key=boundaries.__getitem__)
    largest = boundaries[amplitude]
    runs, successes = count_above(group, largest)
    runs_with_margin, successes_with_margin = count_above(group, largest + ABOVE_BOUNDARY_MARGIN)
    return {
        "max_boundary": largest,
        "delta_phi_at_max": amplitude,
        "runs_above": runs,
        "successes_above": successes,
        "runs_above_with_margin": runs_with_margin,
        "successes_above_with_margin": successes_with_margin,
        "boundary_at_0": boundaries[0],
        "boundary_at_10": boundaries[10],
        "shift_at_10": boundaries[10] - boundaries[0],
    }


def plateau(group, threshold):
    above = group["phi0"] >= threshold
    success = group["full_label"] == "success"
    below_large_amplitude = ~above & (group["delta_phi"] > 3)
    below_large_success = below_large_amplitude & success
    return {
        "homogeneous_threshold": threshold,
        "runs_at_or_above": int(above.sum()),
        "successes_at_or_above": int((above & success).sum()),
        "successes_below": int((~above & success).sum()),
        "runs_below_amplitude_gt_3": int(below_large_amplitude.sum()),
        "successes_below_amplitude_gt_3": int(below_large_success.sum()),
        "successes_below_amplitude_gt_3_range_gt_1": int(
            (below_large_success & (group["range_end"] > 1)).sum()
        ),
    }


def rest_shifts(group):
    full = sampled_boundaries(group, "full")
    drag = sampled_boundaries(group, "drag")
    drag_shift = largest_shift(drag)
    full_decrease = full[0] - full[10] if full[10] is not None else None
    return {
        "full_largest_in_grid_shift": largest_shift(full),
        "drag_largest_shift": drag_shift,
        "full_boundary_at_10": full[10],
        "drag_boundary_at_10": drag[10],
        "full_boundary_decrease_at_10": full_decrease,
        "drag_largest_shift_magnitude_over_full_decrease_at_10": (
            abs(drag_shift["shift"]) / full_decrease if full_decrease else None
        ),
    }


def moving_boundaries(group):
    full = sampled_boundaries(group, "full")
    drag = sampled_boundaries(group, "drag")
    close = max(a for a in full if full[a] is not None and drag[a] is not None
                and abs(full[a] - drag[a]) < BOUNDARY_AGREEMENT)
    measurements = {}
    for amplitude in REQUESTED_AMPLITUDES:
        full_boundary, full_profile = boundary(group, "full", amplitude)
        drag_boundary, _ = boundary(group, "drag", amplitude)
        measurements[str(amplitude)] = {"full": full_boundary, "drag": drag_boundary}
        if full_boundary is None:
            measurements[str(amplitude)]["full_n_inf_span"] = [
                float(np.nanmin(full_profile)), float(np.nanmax(full_profile)),
            ]
    fractions = {}
    for amplitude, crossings in measurements.items():
        if amplitude != "0" and crossings["full"] is not None and crossings["drag"] is not None:
            full_shift = measurements["0"]["full"] - crossings["full"]
            drag_shift = measurements["0"]["drag"] - crossings["drag"]
            fractions[amplitude] = drag_shift / full_shift
    return {
        "boundaries": measurements,
        "drag_fraction_of_full_shift": fractions,
        "largest_sampled_delta_phi_with_gap_lt_0_1": close,
        "gap_at_that_delta_phi": abs(full[close] - drag[close]),
    }


def sub_hubble(group, saved_counts):
    category = group["category"][group["kappa_eff"] > 1]
    if compare.count_categories(category) != saved_counts:
        raise ValueError("Sub-Hubble counts differ from the saved D or E summary")
    return {**saved_counts, "label_disagree": int(np.count_nonzero(category == "label_disagree"))}


def main():
    summary_d = json.loads((DATA / "summary_D.json").read_text(encoding="utf-8"))
    summary_e = json.loads((DATA / "summary_E.json").read_text(encoding="utf-8"))
    result = {"large_field": {}, "plateau": {}, "drag_boundaries": {}, "kappa_eff_gt_1": {}}
    quadratic_rest = {}
    for wavelength in step_e_analysis.WAVELENGTHS:
        groups = summary_d if wavelength == "2pi" else summary_e[wavelength]
        velocity_cases = ("rest", "moving") if wavelength == "2pi" else ("rest",)
        result["drag_boundaries"][wavelength] = {}
        result["kappa_eff_gt_1"][wavelength] = {}
        for potential, cases in groups.items():
            result["drag_boundaries"][wavelength][potential] = {}
            result["kappa_eff_gt_1"][wavelength][potential] = {}
            for case in velocity_cases:
                group = (compare.compare_group(potential, case) if wavelength == "2pi"
                         else step_e_analysis.compare_group(wavelength, potential))
                result["kappa_eff_gt_1"][wavelength][potential][case] = sub_hubble(
                    group, cases[case]["by_kappa_eff"][">1"],
                )
                if case == "rest":
                    shifts = rest_shifts(group)
                    if potential == "quadratic":
                        quadratic_rest[wavelength] = group
                        result["large_field"][wavelength] = large_field(group)
                else:
                    shifts = moving_boundaries(group)
                result["drag_boundaries"][wavelength][potential][case] = shifts
                if potential == "starobinsky":
                    threshold, _ = boundary(group, "full", 0)
                    result["plateau"].setdefault(wavelength, {})[case] = plateau(group, threshold)
                    if case == "moving":
                        rest_threshold = result["plateau"][wavelength]["rest"]["homogeneous_threshold"]
                        result["plateau"][wavelength]["moving_with_rest_threshold"] = plateau(group, rest_threshold)

    largest = max(measurement["max_boundary"] for measurement in result["large_field"].values())
    result["large_field_global_cutoff"] = {"max_boundary": largest, "by_wavelength": {}}
    for wavelength, group in quadratic_rest.items():
        runs, successes = count_above(group, largest)
        runs_with_margin, successes_with_margin = count_above(group, largest + ABOVE_BOUNDARY_MARGIN)
        result["large_field_global_cutoff"]["by_wavelength"][wavelength] = {
            "runs_above": runs,
            "successes_above": successes,
            "runs_above_with_margin": runs_with_margin,
            "successes_above_with_margin": successes_with_margin,
        }

    path = DATA / "summary_F.json"
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
