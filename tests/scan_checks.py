from collections import Counter, defaultdict
import csv
from pathlib import Path

import numpy as np


PHI0_RANGES = {"quadratic": (12, 24), "starobinsky": (4, 9)}
MAIN_KAPPAS = (2 * np.pi,)
MAIN_GRID_SIZES = {"rest": 40, "moving": 20}
SCAN_FIELDS = (
    "potential",
    "velocity_case",
    "phi0",
    "delta_phi",
    "kappa",
    "kappa_eff",
    "mean_potential",
    "n_inf",
    "label",
    "max_constraint_error",
)
RUN_KEYS = ("potential", "phi0", "delta_phi", "kappa", "velocity_case")
PROBLEM_REASONS = {
    "solver_failure", "constraint_violation", "nonfinite", "step_limit", "nonpositive_H",
}


def run_key(row):
    return tuple(row[field] for field in RUN_KEYS)


def load_scan(pattern, *, include_model=False):
    files = sorted(Path("data").glob(pattern))
    assert files, f"No scan archives match data/{pattern}"
    fields = (*SCAN_FIELDS, "model") if include_model else SCAN_FIELDS

    rows = []
    for path in files:
        with np.load(path, allow_pickle=False) as archive:
            missing = set(fields) - set(archive.files)
            assert not missing, f"{path} is missing {sorted(missing)}"
            columns = np.broadcast_arrays(*(archive[field] for field in fields))
            assert columns[0].size, f"{path} contains no runs"
            for values in zip(*(column.flat for column in columns)):
                rows.append(dict(zip(fields, values)))
    return rows


def check_grid(rows, kappas, grid_sizes):
    groups = defaultdict(list)
    for row in rows:
        group = (row["potential"], row["velocity_case"], row["kappa"])
        point = (row["phi0"], row["delta_phi"])
        assert np.isfinite(point).all(), (group, point)
        label = row["label"]
        assert label in {"success", "failure", "numerical_problem"}, (group, point, label)
        if label != "numerical_problem":
            n_inf = row["n_inf"]
            assert np.isfinite(n_inf) and n_inf >= 0, (group, point, n_inf)
            assert (label == "success") == (n_inf >= 60), (group, point, n_inf, label)
        groups[group].append(point)

    expected_groups = {
        (potential, velocity, kappa)
        for potential in PHI0_RANGES
        for velocity in grid_sizes
        for kappa in kappas
    }
    assert set(groups) == expected_groups

    grids = {}
    for group, points in groups.items():
        potential, velocity, _ = group
        size = grid_sizes[velocity]
        unique_points = set(points)
        phi0_values, delta_phi_values = map(set, zip(*points))
        assert len(points) == len(unique_points) == size**2, group
        assert len(phi0_values) == len(delta_phi_values) == size, group
        assert (min(phi0_values), max(phi0_values)) == PHI0_RANGES[potential], group
        assert (min(delta_phi_values), max(delta_phi_values)) == (0, 10), group
        grids[group] = unique_points
    return grids


def check_numerical_problems(rows, scan):
    path = Path("data") / f"numerical_problems_{scan}.csv"
    expected_keys = {run_key(row) for row in rows if row["label"] == "numerical_problem"}
    assert path.is_file(), path

    counts = Counter(dict.fromkeys(PROBLEM_REASONS, 0))
    seen = set()
    with path.open(newline="", encoding="utf-8") as file:
        reader = csv.DictReader(file)
        assert reader.fieldnames == [*RUN_KEYS, "reason"], path
        for row in reader:
            assert None not in row and None not in row.values(), (path, reader.line_num)
            for field in ("phi0", "delta_phi", "kappa"):
                row[field] = float(row[field])
            key = run_key(row)
            reason = row["reason"]
            assert key not in seen, (path, "duplicate run", key)
            assert reason in PROBLEM_REASONS, (path, "unknown reason", reason)
            seen.add(key)
            counts[reason] += 1
    assert seen == expected_keys, (path, "missing runs", expected_keys - seen, "unexpected runs", seen - expected_keys)
    assert len(seen) * 20 <= len(rows), (
        f"{path}: {len(seen)} of {len(rows)} runs are numerical_problem (over 5%); stop for review"
    )

    entries = []
    for line in Path("LOG.md").read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if parts[:2] == ["-", path.as_posix()]:
            entries.append(parts[2:])
    assert entries, f"LOG.md needs a reason-count entry for {path}"
    tokens = entries[-1]
    expected = {f"{reason}={count}" for reason, count in counts.items()}
    required = {f"{reason}={count}" for reason, count in counts.items() if count}
    assert len(tokens) == len(set(tokens)) and required <= set(tokens) <= expected, (path, tokens)
