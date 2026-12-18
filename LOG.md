# LOG

Dated entries, newest at the bottom. Written by the agent after each step.
Format:

    ## YYYY-MM-DD  step X
    - Done: ...
    - Decisions: ... (with reasons)
    - Open problems: ...
    - Deviations from plan: ... (or "none")

---

## 2026-12-16  setup
- Done: created PLAN.md, AGENTS.md and LOG.md.
- Decisions: none yet.
- Open problems: none yet.
- Deviations from plan: none.

## 2026-12-17  step 0 (in progress)
- Done: created the repository layout, Makefile, and draft acceptance tests for A through G. `make test-0` collected all 22 cases, then reported only missing implementation modules in its A, B, and D checks.
- Decisions: the Makefile uses the project virtual environment. Step 0 collects the full suite and runs the checks that reach implementation imports before requiring generated artifacts. Scan tests check the declared grid extents and completeness without fixing a spacing rule.
- Open problems: define A's convergence check, B's equivalence and small-amplitude thresholds, free-field setup and fit window, and tighter tolerances. Clarify C's run explanations and map annotations, D's partially capped or numerical-problem comparisons and evidence requirements, E's wavelength conclusion, F's citations, and G's number provenance. Human test review is pending.
- Deviations from plan: criteria listed under open problems are pending clarification. The test checklist and human-review checkbox are open.

## 2026-12-17  step 0 (acceptance test revision)
- Done: applied the review decisions to Steps A through G. `make test-0` collected 51 cases. Each of the 35 implementation cases reached a missing project module. Scan and report artifact checks were exercised on temporary synthetic data.
- Decisions: summaries use the full run's initial kappa_eff for each pair and keep an explicit unbinned count if kappa_eff equals one or is unavailable for an excluded pair. The wavelength summary groups by kappa before potential and velocity. Evidence and JSON number provenance use slash-delimited keys. Visual convergence, map annotations, comparison plots, and scientific conclusions remain subject to human review.
- Open problems: human review of the revised tests and the proposed output conventions. The solver and scan implementation belong to later steps.
- Deviations from plan: Step B fits total free-field energy in place of instantaneous gradient energy, as directed. Numerical-problem reasons go in CSV with path and counts in this log. A comparison with either run at the 90 e-fold cap uses labels, and pairs with numerical problems are counted as excluded. Unlisted report numbers produce warnings.
