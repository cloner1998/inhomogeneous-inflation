"""Generate the Step E summary, diagnostics and boundary plot from saved scans."""

import json
from pathlib import Path

import matplotlib
import numpy as np

from src import compare, scan
from src.homogeneous import POTENTIALS
from src.step_e_scan import KAPPAS, MODELS, VELOCITY, chunk_paths


matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D


WAVELENGTHS = {"pi": KAPPAS["pi"], "2pi": scan.KAPPA, "4pi": KAPPAS["4pi"]}
LABELS = ("success", "failure", "numerical_problem")


def load_group(wavelength, potential, model, fields):
    if wavelength == "2pi":
        return compare.load_group(potential, VELOCITY, model, fields)
    columns = {field: [] for field in fields}
    for path in chunk_paths(wavelength, potential, model):
        with np.load(path, allow_pickle=False) as chunk:
            for field in fields:
                columns[field].append(chunk[field])
    return {field: np.stack(rows) for field, rows in columns.items()}


def compare_group(wavelength, potential):
    fields = (*scan.RUN_KEYS, "n_inf", "label")
    full = load_group(wavelength, potential, "full", (*fields, "R", "kappa_eff", "mean_potential",
                                                     "phi_min_end", "phi_max_end"))
    drag = load_group(wavelength, potential, "drag", fields)
    for key in scan.RUN_KEYS:
        if not np.array_equal(full[key], drag[key]):
            raise ValueError(f"Mismatched {key} arrays for {wavelength} {potential}")
    delta_n = np.full(full["n_inf"].shape, np.nan)
    category = np.empty(delta_n.shape, dtype="U14")
    for index in np.ndindex(delta_n.shape):
        full_label, drag_label = full["label"][index], drag["label"][index]
        difference, agreement = compare.compare_runs(full["n_inf"][index], drag["n_inf"][index],
                                                    full_label, drag_label)
        if difference is not None:
            delta_n[index] = difference
        if agreement == "disagree":
            agreement = "label_disagree" if full_label != drag_label else "delta_disagree"
        category[index] = agreement

    v_phi0 = POTENTIALS[potential](full["phi0"])[0]
    v_ratio = full["mean_potential"] / v_phi0
    r = full["R"]
    return {
        **{key: full[key] for key in scan.RUN_KEYS},
        "R": r, "kappa_eff": full["kappa_eff"], "category": category, "delta_n": delta_n,
        "n_full": full["n_inf"], "n_drag": drag["n_inf"],
        "full_label": full["label"], "drag_label": drag["label"],
        "V_ratio": v_ratio,
        # Both REST models have the same initial gradient term and zero kinetic energy.
        "H_ratio": np.sqrt((r + v_ratio) / (r + 1)),
        "range_end": full["phi_max_end"] - full["phi_min_end"],
    }


def measure(group):
    labels = {model: {label: int(np.count_nonzero(group[f"{model}_label"] == label))
                      for label in LABELS} for model in MODELS}
    boundaries = {}
    for amplitude in (0, 1, 2, 5, 10):
        boundaries[amplitude] = {}
        for model in MODELS:
            crossings, profile = compare.boundary_locations(group, model, amplitude)
            finite = profile[np.isfinite(profile)]
            boundaries[amplitude][model] = {
                "crossings": crossings,
                "n_inf_span": [float(finite.min()), float(finite.max())] if finite.size else None,
            }

    origin = boundaries[0]["full"]["crossings"]
    if len(origin) != 1:
        raise ValueError("The displacement measurement needs one full-model crossing at δφ=0.")
    shift = None
    for amplitude in group["delta_phi"][0, 1:]:
        crossings, _ = compare.boundary_locations(group, "full", amplitude)
        if any(abs(value - origin[0]) > 0.1 for value in crossings):
            shift = {"delta_phi": float(amplitude), "crossings": crossings}
            break

    mismatch = group["category"] == "label_disagree"
    mismatch_minimum = {key: float(group[key][mismatch].min()) if mismatch.any() else None
                        for key in ("delta_phi", "R")}
    return {
        "labels": labels,
        "agreement": compare.summarize(group),
        "boundaries": boundaries,
        "first_label_disagreement": mismatch_minimum,
        "first_boundary_shift_over_0.1": shift,
        "label_disagreements": int(mismatch.sum()),
        "label_disagreements_range_end_over_1": int(np.count_nonzero(mismatch & (group["range_end"] > 1))),
        "full_labels_in_disagreement": {label: int(np.count_nonzero(mismatch & (group["full_label"] == label)))
                                        for label in LABELS[:2]},
    }


def plot_boundaries(groups):
    colors = {"pi": "#267098", "2pi": "#a35229", "4pi": "#7d478e"}
    wavelength_labels = {"pi": r"$\kappa=\pi$", "2pi": r"$\kappa=2\pi$ (40 × 40)",
                         "4pi": r"$\kappa=4\pi$"}
    # Offset the dashes so wavelength colors remain visible where the curves overlap.
    drag_styles = {name: (offset, (3, 9)) for name, offset in zip(WAVELENGTHS, (0, 4, 8))}
    r_min = min(group["R"][group["R"] > 0].min() for group in groups.values()) / 10
    r_max = max(group["R"].max() for group in groups.values())
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), sharex="row", layout="constrained")
    for (left, right), potential in zip(axes, scan.PHI0_RANGES):
        for wavelength, kappa in WAVELENGTHS.items():
            group = groups[wavelength, potential]
            phi0, amplitudes = group["phi0"][:, 0], group["delta_phi"][0]
            for model in MODELS:
                n_inf = np.ma.masked_where(group[f"{model}_label"] == "numerical_problem", group[f"n_{model}"])
                if not n_inf.count() or not n_inf.min() < 60 <= n_inf.max():
                    continue
                color = colors[wavelength]
                style = "solid" if model == "full" else drag_styles[wavelength]
                contour = left.contour(phi0, amplitudes, n_inf.T, levels=[60], colors=color,
                                       linestyles=[style], linewidths=1.8, corner_mask=False)
                for segment in contour.allsegs[0]:
                    if len(segment) < 2:
                        continue
                    # Subdivide the existing contour before the nonlinear change of axis.
                    points = np.linspace(segment[:-1], segment[1:], 16, endpoint=False, axis=1)
                    field, amplitude = np.vstack((points.reshape(-1, 2), segment[-1])).T
                    r = (kappa * amplitude)**2 / 12
                    right.plot(field, np.where(r > 0, r, np.nan), color=color, ls=style, lw=1.8)

        left.set(xlim=scan.PHI0_RANGES[potential], ylim=(0, 10),
                 ylabel=r"Initial amplitude $\delta\phi$ [$M_{\mathrm{Pl}}$]")
        right.set(yscale="log", ylim=(r_min, r_max), ylabel=r"Initial gradient-to-potential ratio $R$")
        for ax in (left, right):
            ax.set_title(potential.capitalize(), loc="left")
            ax.grid(alpha=0.18)

    for ax in axes[-1]:
        ax.set_xlabel(r"Mean field $\phi_0$ [$M_{\mathrm{Pl}}$]")
    fig.suptitle(r"$N_{\mathrm{inf}}=60$ boundaries from rest")
    fig.legend(handles=[Line2D([], [], color=color, lw=1.8, label=wavelength_labels[name])
                        for name, color in colors.items()] +
                       [Line2D([], [], color="0.25", ls=style, lw=1.8, label=label)
                        for style, label in (("solid", "Full"), ("dashed", "Drag-only"))],
               loc="outside lower center", ncols=5, frameon=False)
    path = Path("figures/fig4_kappa_check.png")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    groups = {(wavelength, potential): compare_group(wavelength, potential)
              for wavelength in WAVELENGTHS for potential in scan.PHI0_RANGES}
    summary = {wavelength: {potential: {VELOCITY: compare.summarize(groups[wavelength, potential])}
                            for potential in scan.PHI0_RANGES} for wavelength in KAPPAS}
    path = scan.DATA / "summary_E.json"
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)

    fields = (*scan.RUN_KEYS, "V_ratio", "H_ratio", "range_end")
    scan.write_chunk(scan.DATA / "diagnostics_E.npz", {
        field: np.concatenate([group[field].ravel() for group in groups.values()]) for field in fields
    })
    plot_boundaries(groups)
    measurements = {wavelength: {potential: measure(groups[wavelength, potential])
                                 for potential in scan.PHI0_RANGES} for wavelength in WAVELENGTHS}
    print(json.dumps(measurements, indent=2))


if __name__ == "__main__":
    main()
