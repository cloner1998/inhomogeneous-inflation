"""Plot the four Step C maps from the saved full-model scan rows."""

from pathlib import Path

import matplotlib
import numpy as np

from src.scan import GRID_SIZES, KAPPA, PHI0_RANGES, chunk_path, group_grid


def main():
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D

    maps = {}
    for potential in PHI0_RANGES:
        for velocity_case in GRID_SIZES:
            phi0, amplitudes = group_grid(potential, velocity_case)
            n_inf, labels = [], []
            for index in range(phi0.size):
                path = chunk_path(potential, velocity_case, index)
                if not path.is_file():
                    raise SystemExit(f"Missing scan row {path}. The complete grid is required for the maps.")
                with np.load(path, allow_pickle=False) as row:
                    n_inf.append(row["n_inf"])
                    labels.append(row["label"])
            maps[potential, velocity_case] = (
                phi0, amplitudes, np.array(n_inf).T, np.array(labels).T == "numerical_problem",
            )

    contour_style = dict(colors="white", linewidths=1.4)
    ratio_style = dict(color="#eea52d", linewidth=1.5, linestyle="--")
    problem_style = dict(marker="x", color="#a22139", linewidth=1.0, markersize=4, linestyle="none")

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex="row", sharey=True, layout="constrained")
    for axes_row, potential in zip(axes, PHI0_RANGES):
        for ax, velocity_case in zip(axes_row, GRID_SIZES):
            phi0, amplitudes, n_inf, problems = maps[potential, velocity_case]
            valid_n_inf = np.ma.array(np.minimum(n_inf, 90), mask=problems)
            mesh = ax.pcolormesh(
                phi0, amplitudes, valid_n_inf, vmin=0, vmax=90, cmap="viridis", shading="nearest",
            )
            if valid_n_inf.count() and valid_n_inf.min() < 60 <= valid_n_inf.max():
                ax.contour(phi0, amplitudes, valid_n_inf, levels=[60], corner_mask=False, **contour_style)
            ax.axhline(np.sqrt(12) / KAPPA, **ratio_style)
            y, x = np.nonzero(problems)
            ax.plot(phi0[x], amplitudes[y], **problem_style)
            ax.set_facecolor("#f4e9ec")
            ax.set_title(f"{potential.capitalize()} · {velocity_case.capitalize()}", loc="left")

    axes[0, 0].set_ylabel(r"Amplitude $\delta\phi$ [$M_{\mathrm{Pl}}$]")
    axes[1, 0].set_ylabel(r"Amplitude $\delta\phi$ [$M_{\mathrm{Pl}}$]")
    for ax in axes[-1]:
        ax.set_xlabel(r"Mean field $\phi_0$ [$M_{\mathrm{Pl}}$]")
    colorbar = fig.colorbar(mesh, ax=axes, label=r"$N_{\mathrm{inf}}$ [e-folds, capped at 90]")
    colorbar.set_ticks([0, 15, 30, 45, 60, 75, 90])
    fig.legend(
        handles=[
            Line2D([], [], color="white", linewidth=1.4, label=r"$N_{\mathrm{inf}} = 60$"),
            Line2D([], [], **ratio_style, label=r"$R = 1$"),
            Line2D([], [], **problem_style, label="Numerical problem"),
        ],
        loc="outside lower center", ncols=3, facecolor="#b2b2b2", framealpha=1,
    )
    path = Path("figures/fig2_efold_maps.png")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
