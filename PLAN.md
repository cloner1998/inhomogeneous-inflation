# Can inflation start from an inhomogeneous universe?

A minimal numerical study. This file is the single source of truth for the
project. The agent may only change status lines and tick checkboxes.

---

## 0. How to use this file

- Work through the steps in order: 0, A, B, C, D, E, F, G.
- Each step has a **Status**, a **Tests** command and a **Done when** line.
- Status values: `not started`, `in progress`, `blocked`, `done`.
- A step becomes `done` only when its tests pass AND a human has reviewed it.
- Log decisions and deviations in `LOG.md`, never in this file.

## 1. Background

- The universe is observed to be nearly homogeneous and spatially flat on large scales.
- Inflation, a period of accelerated expansion, is proposed to explain this.
- Inflation needs the potential energy V(φ) of a scalar field to dominate over its kinetic and gradient energy.
- **Problem:** if inflation requires a smooth patch to begin with, it assumes part of what it is meant to explain.
- The seeds of cosmic structure are generated during inflation, so this question comes before structure formation.

## 2. Research questions

1. For single-field inflation, how large can an initial inhomogeneity be while still giving at least 60 e-folds, and how does this depend on V(φ)?
2. When can the effect of the inhomogeneity be explained by extra Hubble friction alone?
3. Which published trends can a model without local gravity reproduce?

**Scope:** this follows earlier work with reduced models. We do not claim new physics or a solution to the open problem.

## 3. Prior work

| Approach | Main idea or finding | Reference |
|---|---|---|
| Early simulations | First numerical studies of inhomogeneous initial data | Goldwirth & Piran, Phys. Rept. 214 (1992) |
| Attractor argument | Many homogeneous initial states flow to slow roll | Standard result |
| Full numerical relativity | Large-field inflation is robust, small-field is more delicate | East et al., arXiv:1511.05143; Clough et al., arXiv:1608.04408 |
| Starobinsky and Higgs | Sub-Hubble and Hubble-sized fluctuations generically lead to inflation | Joana & Clesse, arXiv:2011.12190 |
| Reduced model | Quartic potential; agrees with numerical relativity; explains the shift by Hubble drag | Bloomfield et al., arXiv:1906.08651 |
| Model building | The problem can be solved in observationally favored models | Linde, arXiv:1710.04278 |
| Skeptical view | Inflation does not smooth generic initial conditions | Garfinkle et al., arXiv:2304.12150 |
| Review | Numerical relativity in cosmology | Aurrekoetxea et al., arXiv:2409.01939 |

## 4. Models

Units: M_Pl = 1 (reduced Planck mass).

### 4.1 Full 1D model

    φ̈ + 3H φ̇ − ∂ₓ²φ / a² + V′(φ) = 0
    Ḣ = −½⟨φ̇²⟩ − ⟨(∂ₓφ)²⟩ / (6a²)
    ṅ = H,   a = exp(n)

Constraint, used only to check the numerics:

    3H² = ⟨ ½φ̇² + (∂ₓφ)² / (2a²) + V ⟩

### 4.2 Drag-only model

A homogeneous field, with the gradient energy replaced by a radiation-like term:

    φ̈ + 3H φ̇ + V′(φ) = 0
    3H² = ½φ̇² + V(φ) + ρ_g / a⁴
    ρ_g = k² δφ² / 4

The a⁻⁴ scaling is an assumption suited to sub-Hubble oscillating modes. It fails for modes that start well outside the Hubble radius.

### 4.3 Potentials

| Name | V(φ) | Role |
|---|---|---|
| Quadratic | ½φ² | Simple large-field contrast, disfavored by observations |
| Starobinsky | (1 − e^(−√(2/3) φ))² | Plateau model |

The overall scale of V can be removed by rescaling t and x in these classical equations.

## 5. Initial data

    φ(x, 0)  = φ₀ + δφ cos(kx)
    a(0) = 1
    H(0) from the constraint
    k = κ H₀,   H₀² = V(φ₀) / 3
    Periodic box of length 2π/k

| Velocity case | Initial velocity | Purpose |
|---|---|---|
| Rest | φ̇ = 0 | Main maps |
| Moving downhill | φ̇ = −√(2 V(φ₀)), uniform in x | Gives Hubble friction something to act on |

- Main wavelength: κ = 2π. Checks: κ = π and κ = 4π.
- Gradient-to-potential ratio: R = κ² δφ² / 12, defined with V(φ₀).
- Also record κ_eff = k / H(0).
- Record ⟨V⟩ separately. For Starobinsky, large δφ reaches the steep side at φ < 0.

## 6. Success criterion

- Acceleration: ⟨φ̇²⟩ < ⟨V⟩. In the drag-only model: ä > 0, including the radiation-like term.
- N_inf: e-folds of the first accelerating phase that lasts at least 1 e-fold.
- **Success:** N_inf ≥ 60.
- Stop a run when any of these holds:
  - N_inf reaches 90;
  - inflation has ended and ⟨ρ⟩ < 0.05;
  - the total number of e-folds reaches 120;
  - H reaches zero.
- Label each run: `success`, `failure` or `numerical_problem`.

## 7. Numerical method

- Language: Python with NumPy, SciPy, Matplotlib and pytest.
- Space: 64 grid points, FFT spectral derivatives.
- Time: adaptive DOP853, rtol = 1e-8, atol = 1e-10, with time in units of 1/H₀.
- State vector: φ(x), φ̇(x), H, n.
- Save for each run: parameters, N_inf, label and largest constraint error.
- Scans (Steps C to E) use rtol = 1e-11 and atol = 1e-13, passed explicitly by the scan code. The solver defaults above stay unchanged. Reason: with rtol = 1e-8 the constraint residual exceeded 1e-5 after inflation ended (see LOG.md).

---

## 8. Steps

### Step 0: setup

- [x] Repository layout created as in `AGENTS.md`
- [x] `Makefile` with `test-A` … `test-F`, `scan`, `figures`, `status`
- [x] Test files written from the "Done when" lines below
- [x] Human has reviewed the tests, then `chmod -R a-w tests/`

**Status:** done
**Tests:** `make test-0` (tests collect and fail only because code is missing)
**Done when:** every step below has a test file, and the human approves them.

### Step A: homogeneous phase space

- [x] Homogeneous solver for both potentials
- [x] Phase-space trajectories plotted
- [x] 60 e-fold thresholds measured from rest

**Status:** done
**Tests:** `make test-A`
**Done when:**
- The measured thresholds match the slow-roll estimates within 5%: φ₀ ≈ 15.6 (quadratic) and φ₀ ≈ 5.45 (Starobinsky).
- Trajectories from different starting points visibly converge to the slow-roll attractor.

**Outputs:** `figures/fig1_phase_space.png`, `data/step_A.npz`

### Step B: solver and validation

- [x] 1D full solver with FFT derivatives
- [x] Drag-only solver
- [x] All validation tests below pass

**Status:** done
**Tests:** `make test-B`
**Done when:**

| Test | Expected result |
|---|---|
| δφ = 0 | Same N_inf as step A |
| Very small δφ | N_inf close to the homogeneous value |
| Free field (V = 0), κ_eff = 20 | Total energy 3H² falls as a⁻⁴ (slope −4 ± 0.4) |
| Constraint | Relative error below 1e-5 |
| 128 grid points instead of 64 | N_inf changes by less than 1 |
| Tighter tolerances | No change of label |
| Drag-only with δφ = 0 | Same as the homogeneous solver |

### Step C: main scan (full 1D)

- [x] Scan code is resumable and parallel
- [x] Rest case scanned
- [x] Moving case scanned
- [x] Failed and `numerical_problem` runs inspected

**Status:** done 
**Tests:** `make test-C` (data files complete, labels valid, no missing grid points)

| Potential | φ₀ range | δφ range | Grid at rest | Grid moving |
|---|---|---|---|---|
| Quadratic | 12 to 24 | 0 to 10 | 40 × 40 | 20 × 20 |
| Starobinsky | 4 to 9 | 0 to 10 | 40 × 40 | 20 × 20 |

**Done when:** all maps exist and `numerical_problem` runs are explained in `LOG.md`.
**Outputs:** `data/scan_full_*.npz`, `figures/fig2_efold_maps.png` (with 60 e-fold boundary and R = 1 line)

### Step D: drag-only comparison

- [x] Drag-only model run on the same grid points, both velocity cases
- [x] Labels compared everywhere
- [x] ΔN = N_full − N_drag computed where both N_inf are below 90
- [x] Disagreement plotted against R, κ_eff and ⟨V⟩(0)/V(φ₀)

**Status:** done
**Tests:** `make test-D`
**Done when:**
- Agreement is defined as matching labels and |ΔN| < 2 where ΔN is defined. If both runs reach 90, the labels alone decide.
- We can state where the simple model works and where it fails.
- Pairs involving a `numerical_problem` run are counted as `excluded`, reported separately and never dropped silently.

**Outputs:** `data/scan_drag_*.npz`, `figures/fig3_drag_vs_full.png`

### Step E: wavelength check

- [x] Steps C (rest case) and D repeated for κ = π and κ = 4π on a 20 × 20 grid

**Status:** done
**Tests:** `make test-E`
**Done when:** we know whether the conclusions depend on wavelength.
**Outputs:** `data/scan_kappa_*.npz`, `figures/fig4_kappa_check.png`

### Step F: comparison with literature

- [x] Each trend in the table marked reproduced, not reproduced or not comparable
- [x] Each entry cites the figure and the paper

**Status:** done
**Tests:** `make test-F` (table complete, every entry has a status)

| Trend to test | Result |
|---|---|
| Large-field inflation tolerates large gradients | Results: see `report/literature_comparison.md`. |
| Sub-Hubble inhomogeneity dilutes before inflation | Results: see `report/literature_comparison.md`. |
| Starobinsky inflation starts despite sub-Hubble and Hubble-sized fluctuations | Results: see `report/literature_comparison.md`. |
| Hubble drag explains the change in e-folds | Results: see `report/literature_comparison.md`. |

The comparison is qualitative, because potentials, dimensions and initial data differ between studies.

### Step G: report

- [x] Report written (about 3 pages)
- [x] Every number traced to a script and a data file
- [x] Human review

**Status:** done
**Tests:** `make test-G` (all figures exist, no hand-typed numbers listed in `report/numbers.txt`)
**Done when:** the report has these sections: question and motivation; background and proposed solutions; models and method; results; limitations; what remains open. - The report also has a section "How this was developed with an AI" and a short reference list.

---

## 9. Hypotheses and interpretation

- **H1:** Starobinsky is somewhat more sensitive to large δφ than the quadratic model.
- **H2:** the drag-only model works for small δφ and fails for large δφ.

| Outcome | Interpretation |
|---|---|
| Drag-only agrees with full 1D | Extra friction is enough to explain the result in that region |
| They disagree and κ_eff < 1 | The a⁻⁴ assumption is a likely cause |
| They disagree and κ_eff > 1 | Spatial structure of the field is a likely cause |
| They disagree and ⟨V⟩(0) differs noticeably from V(φ₀) | The drag-only model leaves out the shift in average potential energy |

Note: at fixed κ, R and κ_eff are both functions of δφ alone, and for R ≫ 1, κ_eff ≈ √12/δφ independent of κ. The κ_eff < 1 criterion therefore coincides with δφ ≳ 3.4 and cannot separate the a⁻⁴ assumption from large amplitude by itself. ⟨V⟩(0)/V(φ₀) depends on φ₀ as well and is the only diagnostic with some independence.
These causes are indications, not proof.

## 10. Limitations

- One spatial dimension and a single inhomogeneous mode initially.
- One shared expansion rate: no local collapse or black holes.
- No quantum fluctuations and no metric perturbations.
- Only two choices of initial velocity.
- The shortcut is least reliable where R > 1. Mark this region on the maps.
- The results say nothing about how probable these initial conditions are.
- Success is judged on box averages with one shared expansion rate. In many successful runs the field ends with a large spread across the box (`phi_min_end`, `phi_max_end`), so parts of the box may not be inflating. Read the maps with this caveat.
- Most of each map has R > 1 (the R = 1 line lies at δφ ≈ 0.55 for κ = 2π).

## 11. Contribution

> We test, in a minimal model, when the effect of initial inhomogeneity on inflation can be explained by Hubble friction alone.

This is our own diagnostic, not a claimed discovery.

## 12. What remains open

- Which initial conditions are natural, and with what probability measure?
- How general is robustness across potentials and three-dimensional initial data?
- What happens before classical general relativity can be trusted?
