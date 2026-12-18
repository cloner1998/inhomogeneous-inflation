"""Generate the Step A phase-space figure and its numerical data."""

from pathlib import Path

import matplotlib
import numpy as np

from src.homogeneous import ATOL, POTENTIALS, RTOL, find_rest_threshold, solve_homogeneous


def generate_step_a(data_path):
    reference = {"quadratic": 15.6, "starobinsky": 5.45}
    target = 60.0
    samples = np.linspace(0, 8, 3201)
    runs = []
    thresholds = []
    trajectory_indices = []
    trajectories = []

    for potential, potential_terms in POTENTIALS.items():
        trials = []
        threshold = find_rest_threshold(potential, target, trials=trials)
        thresholds.append(threshold)
        runs.extend((potential, phi0, 0.0, result) for phi0, result in trials)
        for field_factor, velocity_fraction in zip((1.0, 1.04, 1.08), (0, -0.5, -1)):
            phi0 = threshold * field_factor
            phi_dot0 = velocity_fraction * np.sqrt(2 * potential_terms(phi0)[0])
            result = solve_homogeneous(potential, phi0, phi_dot0, sample_efolds=samples)
            if result.label == "numerical_problem" or not np.isfinite(result.phi).all():
                raise RuntimeError(f"Could not sample {potential} trajectory: {result.stop_reason}")
            trajectory_indices.append(len(runs))
            trajectories.append((result.phi, result.phi_dot, result.hubble))
            runs.append((potential, phi0, phi_dot0, result))

    estimates = np.array(list(reference.values()))
    thresholds = np.array(thresholds)
    phi, phi_dot, hubble = np.moveaxis(trajectories, 1, 0)
    data_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        data_path,
        threshold_potential=list(reference),
        rest_threshold=thresholds,
        slow_roll_estimate=estimates,
        threshold_relative_difference=np.abs(thresholds - estimates) / estimates,
        target_n_inf=target,
        rtol=RTOL,
        atol=ATOL,
        potential=[potential for potential, _, _, _ in runs],
        phi0=[phi0 for _, phi0, _, _ in runs],
        phi_dot0=[phi_dot0 for _, _, phi_dot0, _ in runs],
        n_inf=[result.n_inf for _, _, _, result in runs],
        label=[result.label for _, _, _, result in runs],
        max_constraint_error=[result.max_constraint_error for _, _, _, result in runs],
        stop_reason=[result.stop_reason for _, _, _, result in runs],
        trajectory_indices=trajectory_indices,
        efolds=samples,
        phi=phi,
        phi_dot=phi_dot,
        hubble=hubble,
    )


def plot_phase_space(data, figure_path):
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import AsinhLocator

    fig, axes = plt.subplots(1, 2, figsize=(10, 5), layout="constrained")
    indices = data["trajectory_indices"]
    for ax, potential in zip(axes, data["threshold_potential"]):
        trajectories = np.flatnonzero(data["potential"][indices] == potential)
        fields = data["phi"][trajectories]
        x = np.linspace(fields.min(), fields.max(), 200)
        v, gradient = POTENTIALS[potential](x)
        slow_roll = -gradient / (3 * np.sqrt(v / 3))
        ax.plot(x, slow_roll, "k--", linewidth=1.1, label="Slow-roll approximation")
        for trajectory in trajectories:
            phi = data["phi"][trajectory]
            velocity = data["phi_dot"][trajectory]
            phi0 = data["phi0"][indices[trajectory]]
            v0 = POTENTIALS[potential](phi0)[0]
            fraction = velocity[0] / np.sqrt(2 * v0)
            initial_velocity = (
                "rest" if fraction == 0 else rf"$\dot{{\phi}}_0 = {fraction:g}\sqrt{{2V(\phi_0)}}$"
            )
            label = rf"$\phi_0 = {phi0:.3f}$, {initial_velocity}"
            ax.plot(phi, velocity, marker="o", markevery=[0], markersize=4, label=label)
        linear_width = np.max(np.abs(slow_roll))
        ax.set_yscale("asinh", linear_width=linear_width)
        ax.yaxis.set_major_locator(AsinhLocator(linear_width, numticks=4))
        ax.set_title(potential.capitalize(), loc="left")
        ax.set_xlabel(r"Field $\phi$")
        ax.set_ylabel(r"Field velocity $\dot{\phi}$ (asinh scale)")
        ax.grid(axis="y", alpha=0.25)
        ax.legend(
            loc="upper center", bbox_to_anchor=(0.5, -0.17), ncols=2, frameon=False, fontsize=9
        )

    fig.suptitle("Homogeneous trajectories during the first eight e-folds")
    figure_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure_path, dpi=180)
    plt.close(fig)


def main():
    data_path = Path("data/step_A.npz")
    figure_path = Path("figures/fig1_phase_space.png")
    generate_step_a(data_path)
    with np.load(data_path, allow_pickle=False) as data:
        plot_phase_space(data, figure_path)
        for potential, phi0, difference in zip(
            data["threshold_potential"], data["rest_threshold"],
            data["threshold_relative_difference"],
        ):
            print(f"{potential}: phi0 = {phi0:.7f} ({difference:.2%} from the estimate)")


if __name__ == "__main__":
    main()
