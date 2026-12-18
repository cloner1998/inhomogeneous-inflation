"""Plot the Step D comparison from paired scan arrays."""

from pathlib import Path

import matplotlib
import numpy as np

from src.scan import GRID_SIZES, KAPPA, PHI0_RANGES


matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


FIGURES = Path("figures")


def plot_comparison(groups):
    categories = {
        "agree": ("Agree", "#80bdb4"),
        "label_disagree": ("Label disagreement", "#df7f70"),
        "delta_disagree": (r"$\Delta N$ disagreement only", "#f0ce78"),
        "excluded": ("Excluded", "#b5b5be"),
    }
    boundaries = {"full": ("solid", "#241d27"), "drag": ("dashed", "#713695")}
    ratio_style = dict(color="#234bc0", linestyle="dotted", linewidth=1.6)
    cmap = ListedColormap([color for _, color in categories.values()])
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), sharex="row", sharey=True, layout="constrained")
    for axes_row, potential in zip(axes, PHI0_RANGES):
        for ax, velocity_case in zip(axes_row, GRID_SIZES):
            group = groups[potential, velocity_case]
            phi0, amplitudes = group["phi0"][:, 0], group["delta_phi"][0]
            values = np.zeros(group["category"].shape, dtype=int)
            for index, category in enumerate(categories):
                values[group["category"] == category] = index
            ax.pcolormesh(phi0, amplitudes, values.T, cmap=cmap, vmin=-0.5, vmax=3.5, shading="nearest")
            ax.axhline(np.sqrt(12) / KAPPA, **ratio_style)
            for model, (linestyle, color) in boundaries.items():
                n_inf = np.ma.masked_where(group[f"{model}_label"] == "numerical_problem", group[f"n_{model}"])
                if n_inf.count() and n_inf.min() < 60 <= n_inf.max():
                    ax.contour(phi0, amplitudes, n_inf.T, levels=[60], colors=color,
                               linestyles=linestyle, linewidths=1.5, corner_mask=False)
            ax.set(xlim=(phi0[0], phi0[-1]), ylim=(amplitudes[0], amplitudes[-1]))
            ax.set_title(f"{potential.capitalize()} · {velocity_case}", loc="left")

    for ax in axes[:, 0]:
        ax.set_ylabel(r"Initial amplitude $\delta\phi$ [$M_{\mathrm{Pl}}$]")
    for ax in axes[-1, :]:
        ax.set_xlabel(r"Mean field $\phi_0$ [$M_{\mathrm{Pl}}$]")
    fig.legend(
        handles=[Patch(facecolor=color, label=label) for label, color in categories.values()] + [
            Line2D([], [], color=color, linestyle=style, linewidth=1.5,
                   label=rf"{model.capitalize()} $N_{{\mathrm{{inf}}}}=60$")
            for model, (style, color) in boundaries.items()
        ] + [Line2D([], [], **ratio_style, label=r"$R=1$")],
        loc="outside lower center", ncols=4, frameon=False,
    )
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "fig3_drag_vs_full.png", dpi=180)
    plt.close(fig)


def plot_diagnostics(groups):
    fig, (fraction_ax, delta_ax) = plt.subplots(1, 2, figsize=(11.5, 4.5), layout="constrained")
    colors = {"quadratic": "#2d6b87", "starobinsky": "#984733"}
    styles = {"rest": "solid", "moving": "dashed"}
    all_delta, all_v, all_kappa = [], [], []
    for (potential, velocity_case), group in groups.items():
        category = group["category"]
        valid_count = np.count_nonzero(category != "excluded", axis=0)
        disagreements = np.count_nonzero(np.isin(category, ("label_disagree", "delta_disagree")), axis=0)
        fraction = np.full(valid_count.shape, np.nan)
        np.divide(disagreements, valid_count, out=fraction, where=valid_count > 0)
        fraction_ax.plot(group["R"][0], fraction, color=colors[potential], linestyle=styles[velocity_case],
                         marker=".", markersize=4, label=f"{potential.capitalize()} · {velocity_case}")

        defined = np.isfinite(group["delta_n"])
        all_delta.append(group["delta_n"][defined])
        all_v.append(group["V_ratio"][defined])
        all_kappa.append(group["kappa_eff"][defined])

    fraction_ax.set(xlabel=r"Initial gradient-to-potential ratio $R$", ylabel="Fraction of pairs in disagreement",
                    ylim=(-0.02, 1.02))
    fraction_ax.set_xscale("symlog", linthresh=0.1)
    fraction_ax.set_xlim(left=0)
    fraction_ax.legend(frameon=False, loc="upper left")
    fraction_ax.grid(axis="y", alpha=0.25)

    kappas = np.concatenate(all_kappa)
    scatter = delta_ax.scatter(
        np.concatenate(all_v), np.concatenate(all_delta), c=kappas, s=10, linewidths=0,
        cmap="coolwarm", norm=TwoSlopeNorm(vmin=0, vcenter=1, vmax=max(2, kappas.max(initial=0))), alpha=0.75,
    )
    delta_ax.set(xlabel=r"Initial potential ratio $\langle V\rangle(0)/V(\phi_0)$",
                 ylabel=r"$\Delta N$ [e-folds]", xscale="log")
    delta_ax.axhline(0, color="0.45", linewidth=0.8, zorder=0)
    colorbar = fig.colorbar(scatter, ax=delta_ax, label=r"Full-model $\kappa_{\mathrm{eff}}$")
    colorbar.set_ticks([0, 0.5, 1, 2, 4, 6] if kappas.max(initial=0) >= 6 else [0, 0.5, 1, 2])
    fig.savefig(FIGURES / "fig3b_diagnostics.png", dpi=180)
    plt.close(fig)
