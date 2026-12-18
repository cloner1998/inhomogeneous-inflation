# AGENTS.md

## Project
Minimal 1D numerical study of how initial inhomogeneities affect the onset of
inflation (quadratic and Starobinsky potentials). The full specification is in
`PLAN.md`. If this file and `PLAN.md` disagree, stop and ask.

## Start of every session
1. Read `PLAN.md`, `LOG.md` and `git log --oneline -10`.
2. Say which step you are on and what is left in it.
3. Work on that step only.

## The loop (one step at a time)
1. Read the step in `PLAN.md`, including its "Done when" line.
2. Check that tests for the step exist in `tests/`. If not, write them from
   the "Done when" line and STOP so the human can review them.
3. Implement.
4. Run `make test-<step>`.
5. Only if it passes: tick the box in `PLAN.md`, add an entry to `LOG.md`,
   and commit with the message `step <X>: <what>`.
6. Stop and report. Do not start the next step.

## Rules
- Never edit anything in `tests/` or the plan text of `PLAN.md` without
  asking. You may only tick checkboxes.
- Never weaken a tolerance or skip a test to make it pass. If a test fails,
  report the failure and your diagnosis.
- Do not claim a result you have not computed. Every number in the report
  comes from a script and a saved data file.
- Figures come only from scripts in `src/`, never from hand-typed values.
- If you are unsure about the physics, ask. Do not guess.
- Report every deviation from the plan, even small ones, in `LOG.md`.
- No new dependencies without asking. Allowed: numpy, scipy, matplotlib, pytest.
- Keep the code simple. No frameworks, no abstractions the plan does not need.

## Conventions
- Units: M_Pl = 1 (reduced Planck mass). Time in units of 1/H0.
- Potentials: quadratic V = phi^2 / 2; Starobinsky V = (1 - exp(-sqrt(2/3) phi))^2.
- Averages <...> are spatial averages over the periodic box.
- Success means N_inf >= 60 (definition in `PLAN.md`, section 6).
- Spatial derivatives use FFT; time integration uses scipy DOP853.

## Environment
- Use the virtual environment in `.venv/`. Run everything through it, for
  example `.venv/bin/python` and `.venv/bin/pytest`.
- The Makefile must call `.venv/bin/pytest`, not the system `pytest`.
- Do not install packages. If one is missing, stop and ask.
- Python and package versions are pinned in `requirements.txt`.

## Layout
```text
PLAN.md      specification and checklist
LOG.md       dated log of work, decisions and open problems
src/         code
tests/       acceptance tests (human-reviewed, read-only)
data/        raw scan results (.npz), resumable
figures/     generated only by scripts
report/      final report
Makefile     make test-A ... test-F, make scan, make figures, make status
```

## Data and scans
- Save every run to disk with its parameters.
- Scans must be resumable: skip runs already saved.
- Use multiprocessing for scans. Print progress.

## LOG.md entry format
    ## YYYY-MM-DD  step X
    - Done: ...
    - Decisions: ... (with reasons)
    - Open problems: ...
    - Deviations from plan: ... (or "none")

## Stop and ask a human when
- A test fails and you cannot find the cause in two attempts.
- A result looks surprising or contradicts the literature in `PLAN.md`.
- The plan seems wrong or incomplete.
- A step is finished (always).
