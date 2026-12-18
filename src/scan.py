"""Run and summarize the resumable full-model or drag-only scan."""

import argparse
from collections import Counter
import csv
import fcntl
import multiprocessing as mp
import os
from pathlib import Path
from time import perf_counter

import numpy as np

from src.solver import solve_drag_only, solve_full


DATA = Path("data")
PHI0_RANGES = {"quadratic": (12, 24), "starobinsky": (4, 9)}
GRID_SIZES = {"rest": 40, "moving": 20}
KAPPA = 2 * np.pi
GRID_POINTS = 64
SCAN_RTOL = 1e-11
SCAN_ATOL = 1e-13
RUN_KEYS = ("potential", "phi0", "delta_phi", "kappa", "velocity_case")
REASONS = (
    "solver_failure", "constraint_violation", "nonfinite", "step_limit", "nonpositive_H",
)
TIMING_FIELDS = ("potential", "velocity_case", "wall_seconds", "workers", "rows_saved")


def group_grid(potential, velocity_case):
    size = GRID_SIZES[velocity_case]
    return np.linspace(*PHI0_RANGES[potential], size), np.linspace(0, 10, size)


def chunk_path(potential, velocity_case, index, model="full"):
    return DATA / f"scan_{model}_{potential}_{velocity_case}_row{index:02d}.npz"


def solve_row(job):
    path, potential, velocity_case, phi0, amplitudes, model = job
    options = {"rtol": SCAN_RTOL, "atol": SCAN_ATOL}
    solver = solve_drag_only
    if model == "full":
        solver = solve_full
        options["grid_points"] = GRID_POINTS
    rows = []
    for delta_phi in amplitudes:
        result = solver(potential, phi0, delta_phi, KAPPA, velocity_case, **options)
        if result.label == "numerical_problem" and result.reason not in REASONS:
            raise ValueError(f"Unexpected numerical problem reason: {result.reason!r} at {path}, {delta_phi}")
        end_field = result.phi[..., -1]
        rows.append(dict(
            potential=result.potential, phi0=result.phi0, delta_phi=result.delta_phi,
            kappa=result.kappa, velocity_case=result.velocity_case, n_inf=result.n_inf,
            label=result.label, max_constraint_error=result.max_constraint_error,
            R=result.gradient_to_potential, kappa_eff=result.kappa_eff,
            mean_potential=result.mean_potential, reason=result.reason or "",
            grid_points=result.grid_points if model == "full" else 1, rtol=result.rtol, atol=result.atol,
            phi_min_end=end_field.min(), phi_max_end=end_field.max(),
        ))
    return path, {key: np.array([row[key] for row in rows]) for key in rows[0]}


def write_chunk(path, columns):
    temporary = path.with_suffix(".tmp")
    with temporary.open("wb") as file:
        np.savez_compressed(file, **columns)
    temporary.replace(path)


def write_csv(path, fields, rows):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(fields)
        writer.writerows(rows)
    temporary.replace(path)


def summarize(groups, model):
    problem_rows = []
    rest_maxima = []
    rest_complete = True
    for (potential, velocity_case), jobs in groups.items():
        counts = Counter()
        for path, _, _, phi0, _, _ in jobs:
            if not path.exists():
                if model == "full" and velocity_case == "rest":
                    rest_complete = False
                continue
            with np.load(path, allow_pickle=False) as chunk:
                labels = chunk["label"]
                counts.update(labels)
                for index in np.flatnonzero(labels == "numerical_problem"):
                    problem_rows.append(tuple(chunk[key][index] for key in (*RUN_KEYS, "reason")))
                if velocity_case == "rest":
                    successful = chunk["delta_phi"][labels == "success"]
                    rest_maxima.append((potential, phi0, successful.max() if successful.size else ""))
        counts_text = ", ".join(f"{label}={counts[label]}" for label in ("success", "failure", "numerical_problem"))
        print(f"{potential} {velocity_case}: {sum(counts.values())}/{len(jobs)**2} saved, {counts_text}")

    path = DATA / f"numerical_problems_{model}.csv"
    write_csv(path, (*RUN_KEYS, "reason"), problem_rows)
    reasons = Counter(row[-1] for row in problem_rows)
    print(f"- {path} " + " ".join(f"{reason}={reasons[reason]}" for reason in REASONS))
    if model == "full" and rest_complete:
        write_csv(
            DATA / "full_rest_largest_success.csv",
            ("potential", "phi0", "largest_successful_delta_phi"), rest_maxima,
        )
    return len(problem_rows)


def scan(groups, worker_limit, overwrite, model):
    scan_start = perf_counter()
    pending = {
        group: [job for job in jobs if overwrite or not job[0].exists()]
        for group, jobs in groups.items()
    }
    total_runs = sum(len(job[4]) for jobs in groups.values() for job in jobs)
    problem_count = 0
    if not overwrite:
        for jobs in groups.values():
            for path, potential, velocity_case, phi0, amplitudes, _ in jobs:
                if path.exists():
                    with np.load(path, allow_pickle=False) as chunk:
                        if not ({"rtol", "atol", "phi_min_end", "phi_max_end"} <= set(chunk.files)
                                and np.all(chunk["rtol"] == SCAN_RTOL)
                                and np.all(chunk["atol"] == SCAN_ATOL)):
                            raise SystemExit(f"Incompatible scan row {path}. Move it aside or use --overwrite.")
                        if model == "drag" and not (
                            np.array_equal(chunk["delta_phi"], amplitudes)
                            and np.all(chunk["phi0"] == phi0)
                            and np.all(chunk["kappa"] == KAPPA)
                            and np.all(chunk["potential"] == potential)
                            and np.all(chunk["velocity_case"] == velocity_case)
                        ):
                            raise SystemExit(f"Grid mismatch in {path}. Move it aside or use --overwrite.")
                        problem_count += np.count_nonzero(chunk["label"] == "numerical_problem")

    timings = []
    for (potential, velocity_case), jobs in pending.items():
        if problem_count * 20 > total_runs:
            break
        group_start = perf_counter()
        workers = min(worker_limit, len(jobs))
        rows_saved = 0
        if workers:
            with mp.Pool(workers) as pool:
                for path, columns in pool.imap_unordered(solve_row, jobs):
                    write_chunk(path, columns)
                    rows_saved += 1
                    problem_count += np.count_nonzero(columns["label"] == "numerical_problem")
                    elapsed = perf_counter() - group_start
                    remaining = elapsed / rows_saved * (len(jobs) - rows_saved)
                    print(
                        f"{potential} {velocity_case}: {rows_saved}/{len(jobs)} pending rows saved, "
                        f"{workers} workers, ETA {remaining:.0f} s", flush=True,
                    )
                    if problem_count * 20 > total_runs:
                        break
        elapsed = perf_counter() - group_start
        timings.append((potential, velocity_case, elapsed, workers, rows_saved))
        print(f"{potential} {velocity_case}: {elapsed:.2f} s wall time, {workers} workers", flush=True)

    saved_problem_count = summarize(groups, model)
    elapsed = perf_counter() - scan_start
    timings.append((model, "all", elapsed, max((row[3] for row in timings), default=0),
                    sum(row[4] for row in timings)))
    step = "C" if model == "full" else "D"
    timing_path = DATA / f"step_{step}_scan_timings.csv"
    with timing_path.open("a", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        if file.tell() == 0:
            writer.writerow(TIMING_FIELDS)
        writer.writerows(timings)
    print(f"{model.capitalize()} scan: {elapsed:.2f} s wall time. Timings in {timing_path}.")
    if saved_problem_count * 20 > total_runs:
        raise SystemExit(
            f"{saved_problem_count} numerical_problem runs out of {total_runs} planned "
            f"exceed 5% of the {model} scan. Human review required."
        )


def main():
    worker_limit = len(os.sched_getaffinity(0)) - 2
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=("full", "drag"), default="full")
    parser.add_argument("--workers", type=int, default=worker_limit, help="worker count override")
    parser.add_argument("--overwrite", action="store_true", help="recompute and replace existing rows")
    args = parser.parse_args()
    if not 1 <= args.workers <= worker_limit:
        parser.error(f"workers must be positive and at most CPU count minus two ({worker_limit})")

    groups = {}
    for velocity_case in GRID_SIZES:
        for potential in PHI0_RANGES:
            fields, amplitudes = group_grid(potential, velocity_case)
            jobs = groups[potential, velocity_case] = []
            for index, phi0 in enumerate(fields):
                if args.model == "drag":
                    source = chunk_path(potential, velocity_case, index)
                    if not source.is_file():
                        raise SystemExit(f"Missing Step C row {source}. The drag scan requires the full grid.")
                    with np.load(source, allow_pickle=False) as chunk:
                        if not (
                            chunk["delta_phi"].shape == amplitudes.shape
                            and np.all(chunk["phi0"] == chunk["phi0"][0])
                            and np.all(chunk["potential"] == potential)
                            and np.all(chunk["velocity_case"] == velocity_case)
                            and np.all(chunk["kappa"] == KAPPA)
                            and np.all(chunk["grid_points"] == GRID_POINTS)
                            and np.all(chunk["rtol"] == SCAN_RTOL)
                            and np.all(chunk["atol"] == SCAN_ATOL)
                        ):
                            raise SystemExit(f"Incompatible Step C row {source}.")
                        phi0, amplitudes = chunk["phi0"][0], chunk["delta_phi"]
                path = chunk_path(potential, velocity_case, index, args.model)
                jobs.append((path, potential, velocity_case, phi0, amplitudes, args.model))
    DATA.mkdir(parents=True, exist_ok=True)
    with (DATA / f".scan_{args.model}.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit(f"Another {args.model} scan is already using the data directory.") from None
        scan(groups, args.workers, args.overwrite, args.model)


if __name__ == "__main__":
    main()
