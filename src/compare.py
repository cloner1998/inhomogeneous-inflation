"""Compare the saved Step C and D runs and generate the Step D outputs."""

import json

import numpy as np

from src.homogeneous import POTENTIALS
from src.scan import DATA, GRID_POINTS, GRID_SIZES, PHI0_RANGES, chunk_path, write_chunk


def compare_runs(n_full, n_drag, full_label, drag_label):
    """Return the uncapped e-fold difference and the pair's agreement category."""
    if "numerical_problem" in (full_label, drag_label):
        return None, "excluded"
    delta_n = n_full - n_drag if n_full < 90 and n_drag < 90 else None
    agree = full_label == drag_label and (delta_n is None or abs(delta_n) < 2)
    return delta_n, "agree" if agree else "disagree"


def load_group(potential, velocity_case, model, fields):
    rows = {field: [] for field in fields}
    for index in range(GRID_SIZES[velocity_case]):
        path = chunk_path(potential, velocity_case, index, model)
        with np.load(path, allow_pickle=False) as chunk:
            for field in fields:
                rows[field].append(chunk[field])
    return {field: np.stack(values) for field, values in rows.items()}


def compare_group(potential, velocity_case):
    keys = ("potential", "velocity_case", "phi0", "delta_phi", "kappa")
    results = ("n_inf", "label")
    full = load_group(
        potential, velocity_case, "full", (*keys, *results, "kappa_eff", "phi_min_end", "phi_max_end"),
    )
    drag = load_group(potential, velocity_case, "drag", (*keys, *results))
    for key in keys:
        if not np.array_equal(full[key], drag[key]):
            raise ValueError(f"Full and drag {key} arrays differ for {potential}, {velocity_case}")

    delta_n = np.full(full["n_inf"].shape, np.nan)
    category = np.empty(delta_n.shape, dtype="U14")
    for index in np.ndindex(delta_n.shape):
        full_label, drag_label = full["label"][index], drag["label"][index]
        difference, agreement = compare_runs(full["n_inf"][index], drag["n_inf"][index], full_label, drag_label)
        if difference is not None:
            delta_n[index] = difference
        if agreement == "disagree":
            agreement = "label_disagree" if full_label != drag_label else "delta_disagree"
        category[index] = agreement

    phi0, delta_phi = full["phi0"], full["delta_phi"]
    r = np.square(full["kappa"] * delta_phi) / 12
    phase = 2 * np.pi * np.arange(GRID_POINTS) / GRID_POINTS
    initial_field = phi0[..., None] + delta_phi[..., None] * np.cos(phase)
    terms = POTENTIALS[potential]
    v_phi0 = terms(phi0)[0]
    mean_v = terms(initial_field)[0].mean(axis=-1)
    # The two models share the initial kinetic and gradient energy densities.
    shared_density = v_phi0 * (r + (velocity_case == "moving"))
    return {
        **{key: full[key] for key in keys},
        "R": r, "kappa_eff": full["kappa_eff"], "delta_n": delta_n, "category": category,
        "n_full": full["n_inf"], "n_drag": drag["n_inf"],
        "full_label": full["label"], "drag_label": drag["label"],
        "V_ratio": mean_v / v_phi0,
        "H_ratio": np.sqrt((shared_density + mean_v) / (shared_density + v_phi0)),
        "range_end": full["phi_max_end"] - full["phi_min_end"],
    }


def count_categories(category):
    return {
        "agree": int(np.count_nonzero(category == "agree")),
        "disagree": int(np.count_nonzero(np.isin(category, ("label_disagree", "delta_disagree")))),
        "excluded": int(np.count_nonzero(category == "excluded")),
    }


def summarize(group):
    category, r, kappa_eff = group["category"], group["R"], group["kappa_eff"]
    finite = np.isfinite(kappa_eff)
    if np.any(~finite & (category != "excluded")):
        raise ValueError("Missing full-model kappa_eff for a classified pair")
    unbinned = ~finite | (kappa_eff == 1)
    by_kappa = {
        "<1": count_categories(category[finite & (kappa_eff < 1)]),
        ">1": count_categories(category[finite & (kappa_eff > 1)]),
    }
    if np.any(unbinned):
        by_kappa["unbinned"] = count_categories(category[unbinned])
    return {
        "total": count_categories(category),
        "by_r": {
            "<0.1": count_categories(category[r < 0.1]),
            "0.1_to_1": count_categories(category[(r >= 0.1) & (r <= 1)]),
            ">1": count_categories(category[r > 1]),
        },
        "by_kappa_eff": by_kappa,
    }


def boundary_locations(group, model, amplitude):
    """Find all 60 e-fold crossings of a linearly interpolated rest slice."""
    amplitudes = group["delta_phi"][0]
    phi0 = group["phi0"][:, 0]
    n_inf = np.where(group[f"{model}_label"] == "numerical_problem", np.nan, group[f"n_{model}"])
    hi = np.searchsorted(amplitudes, amplitude)
    if amplitudes[hi] == amplitude:
        profile = n_inf[:, hi]
    else:
        lo = hi - 1
        weight = (amplitude - amplitudes[lo]) / (amplitudes[hi] - amplitudes[lo])
        profile = n_inf[:, lo] + weight * (n_inf[:, hi] - n_inf[:, lo])

    crossings = list(phi0[profile == 60])
    for index in np.flatnonzero((profile[:-1] - 60) * (profile[1:] - 60) < 0):
        weight = (60 - profile[index]) / (profile[index + 1] - profile[index])
        crossings.append(phi0[index] + weight * (phi0[index + 1] - phi0[index]))
    return sorted(crossings), profile


def print_measurements(groups):
    largest = (-np.inf, None, None)
    for key, group in groups.items():
        print(*key)
        defined = np.isfinite(group["delta_n"])
        v_ratio = group["V_ratio"][defined]
        differences = group["delta_n"][defined]
        if differences.size:
            index = np.unravel_index(np.nanargmax(np.abs(group["delta_n"])), defined.shape)
            largest = max(largest, (abs(group["delta_n"][index]), key, index), key=lambda record: record[0])
            if differences.size >= 2 and np.ptp(differences) and np.ptp(v_ratio):
                print(f"  Pearson r = {np.corrcoef(v_ratio, differences)[0, 1]:.8g} ({defined.sum()} pairs)")

        for ratio in ("V_ratio", "H_ratio"):
            print(f"  {ratio} in [{group[ratio].min():.8g}, {group[ratio].max():.8g}]")
        mismatch = group["category"] == "label_disagree"
        low_k = group["kappa_eff"] < 1
        large_range = group["range_end"] > 1
        for label in ("success", "failure"):
            selected = mismatch & (group["full_label"] == label)
            print(f"  Label disagreements with full {label}: {selected.sum()}")
        print(
            f"  Label disagreements: {mismatch.sum()}, kappa_eff < 1: {(mismatch & low_k).sum()}, "
            f"range_end > 1: {(mismatch & large_range).sum()}, both: {(mismatch & low_k & large_range).sum()}, "
            f"delta_n only: {(group['category'] == 'delta_disagree').sum()}"
        )
    _, key, index = largest
    if key is not None:
        fields = ("phi0", "delta_phi", "n_full", "n_drag", "delta_n", "R", "kappa_eff")
        print("Largest absolute delta_n:", *key, {field: groups[key][field][index].item() for field in fields})

    for potential in PHI0_RANGES:
        for amplitude in (0, 1, 2, 5, 10):
            for model in ("full", "drag"):
                crossings, profile = boundary_locations(groups[potential, "rest"], model, amplitude)
                print(f"{potential} {model} delta_phi={amplitude}: "
                      f"{[round(value.item(), 6) for value in crossings]}; "
                      f"slice N_inf in [{np.nanmin(profile):.6g}, {np.nanmax(profile):.6g}]")


def main():
    from src.step_d_figures import plot_comparison, plot_diagnostics

    groups = {}
    summary = {}
    for potential in PHI0_RANGES:
        summary[potential] = {}
        for velocity_case in GRID_SIZES:
            group = compare_group(potential, velocity_case)
            groups[potential, velocity_case] = group
            summary[potential][velocity_case] = summarize(group)
    summary_path = DATA / "summary_D.json"
    temporary = summary_path.with_suffix(".tmp")
    temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    temporary.replace(summary_path)

    diagnostic_fields = ("potential", "velocity_case", "phi0", "delta_phi", "kappa",
                         "V_ratio", "H_ratio", "range_end")
    write_chunk(DATA / "diagnostics_D.npz", {
        field: np.concatenate([group[field].ravel() for group in groups.values()])
        for field in diagnostic_fields
    })
    plot_comparison(groups)
    plot_diagnostics(groups)
    print_measurements(groups)


if __name__ == "__main__":
    main()
