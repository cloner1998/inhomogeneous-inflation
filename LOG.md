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

## 2026-12-18  step C
- Done: implemented the full-model scan, corner convergence check, and map script. The corner pairs met the requested label and N_inf agreement criteria. Measurements are in `data/step_C_convergence.csv`. The first scan invocation saved seven quadratic rest rows and recorded its timing in `data/step_C_scan_timings.csv`.
- Decisions: used uniformly spaced grids with both endpoints, a 64-point production grid, and 20 worker processes with OpenBLAS set to one thread per process. Each chunk contains all amplitudes for one mean field and is published atomically. Applied the 5% limit to all planned Step C runs, matching the scope of `tests/test_C.py`, and stopped when the saved count exceeded that limit.
- Open problems: human review of the scan halt. The remaining scan rows, figure generation, and acceptance and regression tests are pending.
- Deviations from plan: the scan stopped partway through the quadratic rest grid. Step C remains in progress.
- data/numerical_problems_full.csv solver_failure=0 constraint_violation=219 nonfinite=0 step_limit=0 nonpositive_H=0

## 2026-12-18  step C rerun
- Done: corrected e-fold counting at a constraint stop, archived the seven original scan chunks and their CSVs in `data/old_tol_1e-8/`, and completed all four full-model grids and Figure 2. The 64- and 128-point corner results are in `data/step_C_convergence.csv`. Timings, residual maxima, and final field range counts are in `data/step_C_scan_timings.csv` and `data/step_C_scan_summary.csv`. The largest sampled successful amplitude for each rest field is in `data/full_rest_largest_success.csv`. Steps A and B passed after the fix and again after the scan, with nine and thirteen tests passing respectively. All three Step C tests passed. A resume check skipped all 120 chunks without starting workers or changing the archives.
- Decisions: passed `rtol=1e-11`, `atol=1e-13` explicitly in the scan and the corner comparison as specified in Section 7. Saved both tolerances and the final spatial field extrema in the scan archives. Counted the current accelerating phase through the segment endpoint on a constraint stop when it lasted at least one e-fold. The corner comparison met the existing agreement criteria, so the production grid used 64 points.
- Open problems: human review of Step C is pending.
- Deviations from plan: none.
- data/numerical_problems_full.csv solver_failure=0 constraint_violation=0 nonfinite=0 step_limit=0 nonpositive_H=0

## 2026-12-18  step D
- Done: completed the drag-only scan at the saved Step C grid points with explicit `rtol=1e-11` and `atol=1e-13`. Saved 4,000 runs in 120 chunks in 11.45 s using 20 workers per case. A resume check took 0.07 s with zero workers and preserved all full and drag chunk hashes and timestamps. The scan timings are in `data/step_D_scan_timings.csv`. Generated `data/summary_D.json`, `data/diagnostics_D.npz`, and both Figure 3 files from the paired archives. Steps D, A, B, and C passed with 17, 9, 13, and 3 tests respectively.
- Decisions: retained the existing full-model default for `make scan` and selected drag-only with `SCAN_ARGS='--model drag --workers 20'`. Stored one field value per drag run for `grid_points`, with equal final field extrema. Computed both initial H values from their Friedmann constraints using the common initial kinetic and gradient terms. Counted disagreements at each sampled R over classified pairs. Used Pearson correlation over defined differences. Located the requested rest boundaries by interpolating N_inf first in amplitude and then between field values that bracket 60 e-folds, with no extrapolation. At δφ = 10, all 40 full-model Starobinsky rest runs reached the 90 e-fold cap, so that slice has no in-grid 60 e-fold crossing.
- Open problems: human review of Step D is pending.
- Deviations from plan: none.
- data/numerical_problems_drag.csv solver_failure=0 constraint_violation=0 nonfinite=0 step_limit=0 nonpositive_H=0

## 2026-12-18  step E
- Done: checked all eight 64-versus-128 point pairs at δφ = 10 in `data/step_E_convergence.csv`. The labels matched and the largest e-fold difference was 6.002e-10. Saved 3,200 REST runs in 160 chunks across the two new wavelengths and models. `data/step_E_scan_timings.csv` records 2.57 s for the serial convergence check, 28.23 s for the full scan and 5.51 s for the drag-only scan, with 20 workers per active scan grid. The resume check skipped all 160 chunks with zero workers and preserved their hashes. Generated `data/summary_E.json`, `data/diagnostics_E.npz` and `figures/fig4_kappa_check.png` from the saved runs. Steps E, A, B, C and D passed with 4, 9, 13, 3 and 17 tests respectively. Verified Step C and D data hashes against the pre-scan snapshot.
- Decisions: used inclusive, uniformly spaced 20 × 20 grids, 64 points in the full scan and explicit `rtol=1e-11`, `atol=1e-13`. The 5% cutoff uses each model's total across both new wavelengths and both potentials, as in `test_E.py`. The summary contains the two new wavelengths. Diagnostics, boundary plots and reported measurements also use the saved 40 × 40 REST grids at κ = 2π. Used Step D's pair classification, bins, masked contours and slice interpolation. First disagreement and first shift above 0.1 are measured at saved amplitudes. R = 0 is shown in the amplitude panel, and the log R panel shows the positive portion of the same contours.
- Open problems: human review of Step E is pending. The full Starobinsky slices at δφ = 10 reached 90 e-folds throughout the sampled field range for all three wavelengths, so those slices have no in-grid crossing. The full Starobinsky slice at κ = π and δφ = 5 is also entirely above 60.
- Deviations from plan: none.
- data/numerical_problems_kappa_full.csv solver_failure=0 constraint_violation=0 nonfinite=0 step_limit=0 nonpositive_H=0
- data/numerical_problems_kappa_drag.csv solver_failure=0 constraint_violation=0 nonfinite=0 step_limit=0 nonpositive_H=0

## 2026-12-19  step F
- Done: set Step F to in progress and checked the acceptance test against the requested evidence and the saved summary files.
- Decisions: stopped at the evidence-format check as requested. The test accepts one figure basename and one key in `summary_D.json` or `summary_E.json` per row. The proposed boundary and final-field measurements are absent from both accepted summaries. The sub-Hubble agreement counts span the two summaries, and neither summary stores label-only disagreement counts.
- Open problems: agree on an accepted format for the requested measurements. Step E contains only rest runs, so moving-case results at κ = π and κ = 4π are unavailable in the saved scans. The report, data checks, and acceptance runs are pending.
- Deviations from plan: none.

## 2026-12-19  step F evidence check
- Done: probed temporary copies of the Step D and E summaries. Both summary checks rejected the extra top-level `literature` key. The other 19 Step D and E tests passed in the temporary directory. Generated `data/summary_F.json` with `src/step_f_analysis.py` and verified identical regeneration and unchanged hashes for 402 saved scan and summary inputs.
- Decisions: used Step D's linear interpolation for the 60 e-fold boundaries and evaluated extrema on the saved amplitude grid. Counted success with the saved full-model labels. Used the velocity-matched homogeneous slice for the primary Starobinsky counts and saved the moving result with the rest threshold separately. Used the full model's initial κ_eff for the sub-Hubble bin and kept label-only disagreements separate from the broader Step D and E disagreement counts.
- Open problems: stopped before writing the report because the proposed sub-Hubble dilution status is unsupported by the saved scans. The sub-Hubble bin has 1,876 agreements, 84 disagreements, 19 label disagreements, and no exclusions. The drag-only model assumes a^-4 dilution, and the saved scans contain no pre-inflation fluctuation-energy time series. The Step B free-field slope is a separate validation. The Starobinsky moving count is 220/220 at its velocity-matched homogeneous threshold, or 270/280 if the rest threshold is used. Step F remains in progress with both boxes open. The Step F acceptance test and subsequent regression runs are pending.
- Deviations from plan: saved the additional literature measurements separately in `data/summary_F.json` under Option B because the Step D and E validators require exact summary keys.

## 2026-12-19  step F comparison
- Done: wrote `report/literature_comparison.md` with the four trend statuses, evidence citations, notes, and model differences. Added the moving-start drag fractions and rest-case shift ratios to `data/summary_F.json`, preserving every previous value. Steps F, A, B, C, D, and E passed with 1, 9, 13, 3, 17, and 4 tests, respectively.
- Decisions: marked sub-Hubble dilution `not comparable` on human review of the evidence. Used the velocity-matched homogeneous thresholds for the plateau comparison. At κ = 2π and δφ = 10 the full Starobinsky runs reached the 90 e-fold cap across the sampled field range in both velocity cases, so the moving fraction is omitted and the rest ratio is undefined. The quadratic rest ratio is 0.01099795 using the magnitude of the largest drag-only shift divided by the full boundary decrease at δφ = 10.
- Open problems: human review of the Step F report is pending. Step F remains in progress.
- Deviations from plan: kept the Option B measurements in a separate `summary_F.json` because the D and E validators enforce exact keys. Ran the Step A tests against the saved data and plot with `make -o figures test-A` to avoid regenerating them. No production scans were rerun.

## 2026-12-19  step G
- Done: wrote `report/report.md` with the five saved figures, the supplied AI-development text, and the reviewed reference entries. Added 103 scalar provenance entries to `report/numbers.txt`. `src/report_numbers.py` generated `data/report_numbers.json` from saved inputs, including the quadratic equal-average-potential-energy comparison, all-grid label and e-fold-only disagreement counts, and the two near-threshold examples where drag-only succeeds and the full model fails. Step G passed all four checks. Steps A through F passed 9, 13, 3, 17, 4 and 1 checks, respectively. Verified that the saved data, figures and tests were unchanged during verification.
- Decisions: defined both shifts in the equal-energy comparison as positive boundary decreases and used implied decrease divided by observed decrease. Used the author labels and arXiv IDs for Garfinkle et al. and Aurrekoetxea et al. and the supplied bibliographic details for the other entries. The exact small-gap cutoff is uncalibrated, so the report treats differences of a few hundredths as unresolved without giving it as a measured error bound. At fixed kappa, the full model's effective wavelength also depends on the initial mean potential through H(0). The report describes the coupling of the diagnostics without assuming kappa_eff depends on amplitude alone. The acceptance warning concerns model versions in the verbatim AI text and journal details in the references, outside the number manifest's scope.
- Open problems: human review is pending. Step G remains in progress.
- Deviations from plan: ran `make -o figures test-A test-B test-C test-D test-E test-F` after `make test-G` to use the saved homogeneous figure and archive. The acceptance tests exercised the solvers without generating new report evidence or rerunning a scan.

## 2026-12-19  step G report revision
- Done: revised the report's summary, literature context, limitations, captions and AI disclosure. Computed the reciprocal boundary ratios, disagreement fractions and grid-doubling differences from the existing saved files. Step G passed four checks with a warning for display literals outside the full-precision manifest. Steps A to F passed 9, 13, 3, 17, 4 and 1 checks. Verified that the saved data, figures, tests and number manifest retained their hashes.
- Decisions: used the supplied literature details for the early simulations, black-hole coexistence, the specifics of the Garfinkle et al. comparison and the review's section. The project files alone do not document those details or verify the updated reading-history account. Treated the approximate 0.03 boundary resolution as a reporting convention, since the saved grids do not establish that uncertainty bound.
- Open problems: human review is pending. Step G remains in progress.
- Deviations from plan: ran `make -o figures test-A test-B test-C test-D test-E test-F` to use the saved homogeneous figure and archive. Rounded measured values in the report while retaining full precision in the manifest.
