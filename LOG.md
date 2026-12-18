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

## 2026-12-18  step A
- Done: implemented the homogeneous DOP853 solver, measured the positive-field rest thresholds, and generated `data/step_A.npz` and `figures/fig1_phase_space.png`. The archive gives thresholds of 15.3778699 for quadratic and 5.4170800 for Starobinsky, 1.42% and 0.60% below the plan estimates, respectively. All nine cases passed in `make test-A`.
- Decisions: used the expanding Friedmann root for initial H and evolved H independently to measure the largest relative constraint residual at accepted points. DOP853 events locate crossings of V − φ̇² = 0. A run already accelerating starts its first interval at zero e-folds. An accelerating interval contributes only if it reaches one e-fold. The first qualifying interval determines N_inf, with its duration counted up to the integration stop if it is still accelerating. The low-density stop can occur during deceleration after any accelerating interval or at any point after the qualifying interval ends. The threshold search bisects the positive-field branch and reports the smallest passing endpoint found. The plot samples the first eight e-folds at fields spanning 1.00 to 1.08 times the measured threshold, pairing increasing field with initial velocities of 0, −0.5√(2V), and −√(2V). The vertical scale is symmetric logarithmic and the dashed curve is the slow-roll approximation.
- Open problems: human review of Step A is pending. Its status remains in progress.
- Deviations from plan: when V(φ₀) = 0 and the field is moving, the time unit uses the positive initial H because the specified H₀ then vanishes. A solver budget of 1000 scaled time units returns `numerical_problem` if no physical stop was reached. Neither exception occurred in the saved runs. The existing `figures` command is a prerequisite of `test-A` so the ignored data archive is generated in a fresh checkout.

## 2026-12-18  step A
- Done: replotted Figure 1 with 3,201 output samples per trajectory over the first eight e-folds and regenerated `data/step_A.npz`. All nine cases passed in `make test-A`.
- Decisions: labeled each starting field in its panel legend and used an inverse hyperbolic sine velocity scale for a smooth transition through the low-velocity range. The regenerated archive agrees with the previous one at the original sampling points, and the run summaries match exactly.
- Open problems: human review of Step A is pending.
- Deviations from plan: none.

## 2026-12-18  step B
- Done: implemented the full 1D and drag-only solvers using Step A's e-fold counting and stop logic. All 13 cases passed in `make test-B` and all nine passed in `make test-A`. `src/validate_step_b.py` saved the reference runs, validation measurements and single-call timings in `data/step_B_validation.npz`. The fitted free-field slope was −4.00002129 and the largest relative constraint error in the archive was 6.553e-6 in that run. Checked the initial velocity and Friedmann constraint in the moving case for both models and potentials, with results saved in `data/step_B_moving_check.npz`.
- Decisions: the periodic grid covers one comoving wavelength, 2π/k, with no duplicate endpoint. The default κ is 2π and k uses the potential-derived H₀. Explicit k is required for inhomogeneous initial data with V(φ₀) = 0. In that case κ and R are undefined, and time is scaled by the constraint-derived initial H. The full model uses dimensionless rates internally, returns physical field velocities and H, and computes mean squared gradients by Parseval's identity with weights consistent with the FFT Laplacian, including the Nyquist mode. The largest value of |3H² − ρ|/ρ on accepted integration outputs is checked after each segment against a 1e-5 threshold. Drag-only H comes from its algebraic constraint and its residual measures roundoff. Reaching nonpositive H is reported as a numerical problem in Step B.
- Open problems: human review is pending. Step B remains in progress.
- Deviations from plan: with human approval, a sampled free-field run may end at the last requested e-fold because V = 0 precludes acceleration and the inherited 1,000-scaled-time-unit budget expires before 120 e-folds. The initial implementation integrated physical rates with scaled time and failed the free-field case with residual 2.712e-5. A tighter diagnostic reduced it to 7.650e-7. Expressing both rates in the integrator's time units reduced the residual at the required tolerances without changing the 1e-5 threshold. The tight-tolerance test also checks |ΔN_inf| < 0.1 alongside label agreement.
