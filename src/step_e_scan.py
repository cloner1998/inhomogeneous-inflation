"""Check spatial convergence and run the resumable Step E wavelength scans."""

import argparse
from collections import Counter
import csv
import fcntl
import multiprocessing as mp
import os
from time import perf_counter

import numpy as np

from src import scan


KAPPAS = {"pi": np.pi, "4pi": 4 * np.pi}
SIZE = 20
VELOCITY = "rest"
MODELS = ("full", "drag")
CONVERGENCE = scan.DATA / "step_E_convergence.csv"
TIMINGS = scan.DATA / "step_E_scan_timings.csv"
TIMING_FIELDS = ("stage", "model", "wavelength", "potential", "wall_seconds", "workers", "rows_saved")


def time_stage(stage, model, wavelength, potential, start, workers, rows_saved):
    elapsed = perf_counter() - start
    with TIMINGS.open("a", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        if file.tell() == 0:
            writer.writerow(TIMING_FIELDS)
        writer.writerow((stage, model, wavelength, potential, elapsed, workers, rows_saved))
    print(f"{stage} {model} {wavelength} {potential}: {elapsed:.2f} s, {workers} workers", flush=True)


def convergence_parameters():
    for kappa in KAPPAS.values():
        for potential, endpoints in scan.PHI0_RANGES.items():
            for phi0 in endpoints:
                yield dict(potential=potential, phi0=phi0, delta_phi=10.0, kappa=kappa,
                           velocity_case=VELOCITY, rtol=scan.SCAN_RTOL, atol=scan.SCAN_ATOL)


def check_convergence():
    start = perf_counter()
    rows = []
    for parameters in convergence_parameters():
        row = dict(parameters)
        for points in (64, 128):
            result = scan.solve_full(**parameters, grid_points=points)
            row.update({f"n_inf_{points}": result.n_inf, f"label_{points}": result.label,
                        f"max_constraint_error_{points}": result.max_constraint_error,
                        f"reason_{points}": result.reason or ""})
        difference = abs(row["n_inf_64"] - row["n_inf_128"])
        row["abs_delta_n_inf"] = difference
        row["needs_review"] = difference > 1 or row["label_64"] != row["label_128"]
        rows.append(row)
        print(f"{row['potential']} κ={row['kappa'] / np.pi:g}π φ0={row['phi0']}: "
              f"64 points {row['n_inf_64']:.9f} ({row['label_64']}), "
              f"128 points {row['n_inf_128']:.9f} ({row['label_128']}), "
              f"difference {difference:.6g}", flush=True)
    scan.write_csv(CONVERGENCE, rows[0], (row.values() for row in rows))
    time_stage("convergence", "full", "all", "all", start, 1, len(rows))
    if any(row["needs_review"] for row in rows):
        raise SystemExit(f"Corner convergence check requires review. See {CONVERGENCE}.")


def require_convergence():
    if not CONVERGENCE.is_file():
        raise SystemExit("Run this command with --check before starting the scans.")
    with CONVERGENCE.open(newline="", encoding="utf-8") as file:
        pairs = list(csv.DictReader(file))
    parameters = list(convergence_parameters())
    if len(pairs) != len(parameters) or any(
        row["needs_review"] != "False" or any(row[key] != str(value) for key, value in expected.items())
        for row, expected in zip(pairs, parameters)
    ):
        raise SystemExit(f"The saved convergence check requires review. See {CONVERGENCE}.")


def chunk_paths(wavelength, potential, model):
    return [scan.DATA / f"scan_kappa_{model}_{wavelength}_{potential}_rest_row{index:02d}.npz"
            for index in range(SIZE)]


def worker_kappa(kappa):
    # Reuse Step C/D's row solver with this pool's wavelength.
    scan.KAPPA = kappa


def run_scan(model, worker_limit):
    start = perf_counter()
    groups = {}
    amplitudes = np.linspace(0, 10, SIZE)
    problems = []
    for wavelength, kappa in KAPPAS.items():
        for potential, endpoints in scan.PHI0_RANGES.items():
            jobs = groups[wavelength, potential] = []
            for path, phi0 in zip(chunk_paths(wavelength, potential, model), np.linspace(*endpoints, SIZE)):
                if not path.is_file():
                    jobs.append((path, potential, VELOCITY, phi0, amplitudes, model))
                    continue
                with np.load(path, allow_pickle=False) as chunk:
                    expected = dict(potential=potential, velocity_case=VELOCITY, phi0=phi0, kappa=kappa,
                                    model=model, rtol=scan.SCAN_RTOL, atol=scan.SCAN_ATOL,
                                    grid_points=scan.GRID_POINTS if model == "full" else 1)
                    required = {"R", "kappa_eff", "phi_min_end", "phi_max_end", "mean_potential",
                                "n_inf", "label", "reason", "max_constraint_error"}
                    if not (required <= set(chunk.files) and np.array_equal(chunk["delta_phi"], amplitudes)
                            and all(key in chunk and np.all(chunk[key] == value) for key, value in expected.items())):
                        raise SystemExit(f"Incompatible Step E scan row {path}.")
                    add_problems(problems, chunk)

    total_runs = len(groups) * SIZE**2
    workers_used = rows_saved = 0
    try:
        for (wavelength, potential), jobs in groups.items():
            if len(problems) * 20 > total_runs:
                break
            group_start = perf_counter()
            workers = min(worker_limit, len(jobs))
            saved = 0
            if workers:
                with mp.Pool(workers, initializer=worker_kappa, initargs=(KAPPAS[wavelength],)) as pool:
                    for path, columns in pool.imap_unordered(scan.solve_row, jobs):
                        columns["model"] = np.full(SIZE, model)
                        scan.write_chunk(path, columns)
                        add_problems(problems, columns)
                        saved += 1
                        remaining = (perf_counter() - group_start) / saved * (len(jobs) - saved)
                        print(f"{model} {wavelength} {potential}: {saved}/{len(jobs)} pending rows saved, "
                              f"{workers} workers, ETA {remaining:.0f} s", flush=True)
                        if len(problems) * 20 > total_runs:
                            break
            time_stage("scan", model, wavelength, potential, group_start, workers, saved)
            workers_used = max(workers_used, workers)
            rows_saved += saved
    finally:
        problem_path = scan.DATA / f"numerical_problems_kappa_{model}.csv"
        scan.write_csv(problem_path, (*scan.RUN_KEYS, "reason"), sorted(problems))
        reasons = Counter(row[-1] for row in problems)
        print(f"- {problem_path} " + " ".join(f"{reason}={reasons[reason]}" for reason in scan.REASONS))
        time_stage("scan", model, "all", "all", start, workers_used, rows_saved)
    if len(problems) * 20 > total_runs:
        raise SystemExit(f"{len(problems)} numerical_problem runs out of {total_runs} planned "
                         f"exceed 5% of the Step E {model} scan. Human review required.")


def add_problems(problems, columns):
    for index in np.flatnonzero(columns["label"] == "numerical_problem"):
        problems.append(tuple(columns[key][index] for key in (*scan.RUN_KEYS, "reason")))


def main():
    worker_limit = max(1, len(os.sched_getaffinity(0)) - 2)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="run the convergence check only")
    parser.add_argument("--workers", type=int, default=worker_limit)
    args = parser.parse_args()
    if not 1 <= args.workers <= worker_limit:
        parser.error(f"workers must be between 1 and {worker_limit}")
    scan.DATA.mkdir(parents=True, exist_ok=True)
    with (scan.DATA / ".scan_E.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit("Another Step E scan is running.") from None
        if args.check:
            check_convergence()
        else:
            require_convergence()
            for model in MODELS:
                run_scan(model, args.workers)


if __name__ == "__main__":
    main()
