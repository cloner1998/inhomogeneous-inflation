# Can inflation start from an inhomogeneous universe?

Sajjad Yami, December 2026. Cosmology course assignment.

## Question and motivation

Inflation could explain why the universe is nearly homogeneous and flat on large scales and supply the seeds of later structure. If inflation requires a smooth patch to start, it assumes part of what it is meant to explain.

How large can an initial inhomogeneity be while still allowing 60 e-folds of single-field inflation, and how does this depend on the potential? When does extra Hubble friction account for the effect? Which published trends survive without local gravity?

We test, in a minimal model, when the effect of initial inhomogeneity on inflation can be explained by Hubble friction alone. We make no claim of new physics or a solution to the initial-conditions problem in this reduced-model follow-up.

## Summary of findings

- Validation passed. The rest thresholds are 15.378 (quadratic) and 5.417 (Starobinsky).
- At amplitude 10, the quadratic boundary drops by 1.623, 1.398 and 1.249 at $\kappa=\pi$, $2\pi$ and $4\pi$, which is 72–94% of the equal-average-energy estimate.
- For moving starts, drag-only follows the full model at small and moderate amplitudes. From rest it captures only about 1% of the quadratic shift.
- All sampled Starobinsky runs above their velocity-matched threshold succeed. Large-amplitude successes below it end with large field spreads.
- We reproduce three literature trends within scope. One is not comparable.

## Background and proposed solutions

As described by Joana and Clesse, early simulations by Goldwirth and Piran (1992) found that large-field inflation needed homogeneity over several Hubble radii and that sub-Hubble fluctuations typically did not lead to inflation. East et al., Clough et al. and Joana and Clesse use numerical relativity in three spatial dimensions and time. Their work finds that large-field and plateau inflation can tolerate inhomogeneity, with black holes forming in some regions while inflation continues elsewhere. [Joana and Clesse](https://arxiv.org/abs/2011.12190), [East et al.](https://arxiv.org/abs/1511.05143), [Clough et al.](https://arxiv.org/abs/1608.04408)

Garfinkle, Ijjas and Steinhardt conclude from numerical relativity in three spatial dimensions and time, with variation along one direction and a quadratic potential, that inflation does not smooth generic initial conditions. They argue that special initial data used in earlier work, such as zero initial field velocity and zero shear, favour inflation. Aurrekoetxea, Clough and Lim review the problem in their section on inflation and the initial conditions problem. The literature is not settled. [Garfinkle et al.](https://arxiv.org/abs/2304.12150), [Aurrekoetxea et al.](https://arxiv.org/abs/2409.01939)

Bloomfield et al. use a quartic potential and a Hartree treatment with quantum fluctuations. Their comparison motivates testing whether extra Hubble friction on a field that starts downhill can account for the inhomogeneous result. [Bloomfield et al.](https://arxiv.org/abs/1906.08651)

## Models and method

We set the reduced Planck mass to unity. Angular brackets denote a spatial average over a periodic box. We use $V(\phi)=\phi^2/2$ for the quadratic potential and $V(\phi)=(1-e^{-\sqrt{2/3}\,\phi})^2$ for Starobinsky. The overall potential scale can be absorbed into the time and space units.

The full model evolves a spatially varying field and one expansion rate $H$, with $a=e^n$.

$$
\ddot\phi+3H\dot\phi-\frac{\partial_x^2\phi}{a^2}+V'(\phi)=0,\qquad
\dot H=-\tfrac12\langle\dot\phi^2\rangle-\frac{\langle(\partial_x\phi)^2\rangle}{6a^2},\qquad \dot n=H.
$$

We use $3H^2=\rho=\langle\dot\phi^2/2+(\partial_x\phi)^2/(2a^2)+V\rangle$ to initialize $H$ and then check the constraint. The drag-only model evolves a homogeneous field and treats the initial gradient energy as radiation, an approximation motivated by oscillating sub-Hubble modes.

$$
\ddot\phi+3H\dot\phi+V'(\phi)=0,\qquad
3H^2=\dot\phi^2/2+V(\phi)+\rho_g/a^4,\qquad
\rho_g=k^2\delta\phi^2/4,\qquad \dot n=H.
$$

We start with $\phi(x,0)=\phi_0+\delta\phi\cos(kx)$ in the full model and $\phi(0)=\phi_0$ in drag-only, with $a(0)=1$. The box length is $2\pi/k$, with $k=\kappa H_0$ and $H_0^2=V(\phi_0)/3$. Both models start at rest or with the uniform downhill velocity $-\sqrt{2V(\phi_0)}$. The main maps use $\kappa=2\pi$, and rest checks also use $\pi$ and $4\pi$. We record $R=\kappa^2\delta\phi^2/12$ (gradient energy relative to $V(\phi_0)$), $\kappa_{\rm eff}=k/H(0)$ and $\langle V\rangle(0)$. Large Starobinsky perturbations can reach the steep side at $\phi<0$.

Acceleration means $\langle\dot\phi^2\rangle<\langle V\rangle$ in the full model and $\ddot a>0$ with the radiation term included in drag-only. We count the e-folds $N_{\rm inf}$ of the first accelerating interval that lasts at least one e-fold. We label a run successful at $N_{\rm inf}\ge60$. Runs stop at 90 inflationary e-folds, after inflation ends and $\rho<0.05$, at 120 total e-folds, or at $H=0$. Numerical failures receive a separate label.

We use FFT spatial derivatives on 64 points and adaptive DOP853 with time in units of $1/H_0$. The default relative and absolute tolerances are `1e-8` and `1e-10`. We tighten them to `1e-11` and `1e-13` for the scans because the earlier settings let the relative constraint residual exceed `1e-5` after inflation ended.

In the validation tests, both solvers recovered the homogeneous result at zero amplitude, and a small perturbation left the result close to the homogeneous one. Doubling spatial resolution changed $N_{\rm inf}$ by $4.224\times10^{-8}$ for quadratic and $9.667\times10^{-9}$ for Starobinsky in the saved validation runs (`step_B_validation.npz`). Tightening the tolerances preserved the labels. The largest relative constraint residual was $6.553\times10^{-6}$. With $V=0$ and $\kappa_{\rm eff}=20$, the fitted slope of $\log(3H^2)$ against $\log a$ was -4.000, consistent with radiation-like redshifting in that limit.

Code, plan, tests and log: github.com/cloner1998/inhomogeneous-inflation

## Results

### Homogeneous thresholds from rest

The measured $60$-e-fold thresholds in $\phi_0$ were 15.378 for the quadratic potential and 5.417 for Starobinsky. Both were within the planned tolerance of the slow-roll estimates. The homogeneous trajectories converge toward slow roll.

![Phase-space trajectories for both potentials](../figures/fig1_phase_space.png)

*Figure 1. Quadratic trajectories start at $\phi_0=15.378$, 15.993 and 16.608, and Starobinsky trajectories start at $\phi_0=5.417$, 5.634 and 5.850. For each potential the lowest field starts from rest and the others start downhill. The dashed line is the slow-roll approximation.*

### Full-model maps

From rest, the quadratic boundary stays near its homogeneous value at small amplitudes and moves to lower $\phi_0$ at larger amplitudes. With downhill velocity it starts higher and falls as amplitude increases. The Starobinsky boundary also moves to lower $\phi_0$ at large amplitude. At $\delta\phi=10$, every sampled Starobinsky field in both velocity cases reaches the 90-e-fold cap. See Limitations for the large final field spread in these runs. There is no crossing inside those slices.

![Full-model e-fold maps for both potentials and velocity cases](../figures/fig2_efold_maps.png)

*Figure 2. Full-model maps at $\kappa=2\pi$, with the success boundary and the $R=1$ line.*

For quadratic rest starts, the exact initial average is $\langle V\rangle=(\phi_0^2+\delta\phi^2/2)/2$. Holding it fixed at its value for the zero-amplitude boundary $b_0$ gives $b_{\rm eq}=\sqrt{b_0^2-\delta\phi^2/2}$. This estimate overpredicts every measured decrease in the table, with a larger ratio at shorter wavelengths. The cause of the shift remains open.

| $\kappa$ | $\delta\phi$ | $b_0$ | $b_{\rm eq}$ | Implied decrease | Full decrease | Implied / full | Full / implied |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $\pi$ | 5 | 15.375 | 14.963 | 0.412 | 0.370 | 1.113 | 0.899 |
| $\pi$ | 10 | 15.375 | 13.652 | 1.723 | 1.623 | 1.061 | 0.942 |
| $2\pi$ | 5 | 15.378 | 14.966 | 0.412 | 0.183 | 2.250 | 0.444 |
| $2\pi$ | 10 | 15.378 | 13.656 | 1.722 | 1.398 | 1.232 | 0.812 |
| $4\pi$ | 5 | 15.375 | 14.963 | 0.412 | 0.084 | 4.902 | 0.204 |
| $4\pi$ | 10 | 15.375 | 13.652 | 1.723 | 1.249 | 1.379 | 0.725 |

The $\pi$ and $4\pi$ rows use $20\times20$ grids, so we treat differences below about 0.03 in $\phi_0$ as unresolved, a scale roughly one third of the full decrease at $4\pi$ and $\delta\phi=5$.
The two values of $b_0$ reflect interpolation on 20- and 40-point grids; the homogeneous threshold is 15.378.

### Drag-only comparison

With downhill velocity, both boundaries move to smaller fields. The fraction of the full shift captured by drag-only uses each model's zero-amplitude boundary as its baseline. From rest at the main wavelength, the largest drag-only shifts are -0.015 for quadratic and 0.002 for Starobinsky. The full quadratic shift reaches -1.398 at $\delta\phi=10$. The full Starobinsky shift reaches -1.268 at the largest sampled amplitude with a crossing.

| $\delta\phi$ | Quadratic full | Quadratic drag | Drag fraction | Starobinsky full | Starobinsky drag | Drag fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 16.108 | 16.108 | — | 6.133 | 6.133 | — |
| 1 | 15.914 | 15.928 | 0.926 | 5.911 | 5.950 | 0.824 |
| 2 | 15.727 | 15.770 | 0.886 | 5.728 | 5.793 | 0.839 |
| 3 | 15.599 | 15.679 | 0.844 | 5.566 | 5.700 | 0.764 |
| 4 | 15.475 | 15.622 | 0.767 | 5.097 | 5.645 | 0.470 |
| 5 | 15.328 | 15.585 | 0.671 | 4.358 | 5.610 | 0.294 |
| 10 | 14.047 | 15.498 | 0.296 | No crossing | 5.523 | — |

We count matching labels as agreement when either run reaches the cap. For uncapped pairs we also require $|N_{\rm full}-N_{\rm drag}|<2$. The four main comparisons had no numerical exclusions.

| Potential | Start | Label disagreements | E-fold-only disagreements |
| --- | --- | ---: | ---: |
| Quadratic | Rest | 66 | 320 |
| Quadratic | Moving | 11 | 95 |
| Starobinsky | Rest | 279 | 67 |
| Starobinsky | Moving | 73 | 35 |

At $\phi_0=15.385$ in the quadratic rest map, the full model fails and drag-only succeeds at $\delta\phi=1.026$ and $1.282$. The respective $(N_{\rm full},N_{\rm drag})$ pairs are (59.883, 60.040) and (59.853, 60.009), with each gap about a sixth of an e-fold.

![Full versus drag-only comparison across the main grids](../figures/fig3_drag_vs_full.png)

*Figure 3. Full and drag-only boundaries at the main wavelength. Teal marks agreement, yellow an e-fold-only disagreement, red a label disagreement and grey an excluded pair.*

![Drag-only agreement and e-fold differences against the initial diagnostics](../figures/fig3b_diagnostics.png)

*Figure 3b. Pair diagnostics using $R$, $\kappa_{\rm eff}$ and $\langle V\rangle(0)/V(\phi_0)$.*

### Wavelength check

At both amplitudes in the quadratic rest table, the full boundary drops most at $\kappa=\pi$ and least at $4\pi$. The Starobinsky rest boundary has already left the sampled field range at $\delta\phi=5$ for $\kappa=\pi$, while the two shorter wavelengths still have a crossing. By $\delta\phi=10$, all three slices reach the cap at every sampled field. The full-model boundary shifts from rest are largely absent in drag-only at all three wavelengths.

Among rest pairs at $\kappa=\pi$, $2\pi$ and $4\pi$, respectively, the fractions in disagreement are 31%, 24% and 21% for quadratic and 25%, 22% and 18% for Starobinsky. These fractions use the total classified pairs in `summary_D.json` and `summary_E.json`.

![Rest-model success boundaries across the three wavelengths](../figures/fig4_kappa_check.png)

*Figure 4. Rest boundaries by amplitude and initial gradient ratio. Colours indicate wavelength, with solid lines for the full model and dashed lines for drag-only.*

### Comparison with the literature

**Large-field tolerance of large gradients (reproduced)**

All sampled quadratic rest runs above the largest boundary across the three wavelengths succeeded. The trend holds through the largest gradients sampled. [Clough et al.](https://arxiv.org/abs/1608.04408)

**Sub-Hubble dilution before inflation (not comparable)**

Agreement in the initially sub-Hubble bin is consistent with the drag-only dilution assumption. The saved production runs lack the time series needed to measure the dilution. [Bloomfield et al.](https://arxiv.org/abs/1906.08651)

**Starobinsky inflation with sub-Hubble and Hubble-sized fluctuations (reproduced)**

Every sampled full-model run at or above the velocity-matched homogeneous threshold succeeded. This comparison concerns initial fields on the plateau and uses box-averaged success. [Joana and Clesse](https://arxiv.org/abs/2011.12190)

**Hubble drag and the change in e-folds (reproduced)**

For moving starts with small to moderate amplitudes, the drag-only boundary follows the full boundary. Agreement weakens at larger amplitudes. Drag-only accounts for little of the full-model shift from rest, with the largest drag-only shift at $\kappa=2\pi$ only 0.011 of the magnitude of the full quadratic shift at $\delta\phi=10$ (`summary_F.json`). The paper's drag mechanism concerns starts with velocity. [Bloomfield et al.](https://arxiv.org/abs/1906.08651)

### Hypotheses

H1, that Starobinsky is more fragile at large amplitude, is not supported on our criterion. At the largest amplitude every tested Starobinsky $\phi_0$ succeeds. This apparent robustness may reflect the shared expansion rate, especially in successful runs with a large final field spread.

H2 is consistent with the data. For moving starts, drag-only follows the full model at small and moderate amplitudes and diverges at larger amplitudes. From rest the drag-only boundary hardly shifts, while the full-model boundary does. At fixed $\kappa$, $R$ is set by $\delta\phi$, and the gradient contribution to $H(0)$ ties $\kappa_{\rm eff}$ to the same amplitude. In the full model, the initial mean potential also enters $H(0)$. The condition $\kappa_{\rm eff}<1$ therefore cannot separate a failure of the $a^{-4}$ assumption from other large-amplitude effects.

## Limitations

We evolve one spatial dimension, start with one spatial mode and use two choices of initial velocity. The common expansion rate excludes local gravitational collapse and black holes. We omit metric perturbations and quantum fluctuations. Most of each map has $R>1$, where the shortcut is least reliable. The scans cannot assign probabilities to initial conditions. Our main maps use zero initial field velocity, a choice Garfinkle et al. argue favours inflation, while the moving case partly relaxes that choice and we vary neither shear nor curvature. [Garfinkle et al.](https://arxiv.org/abs/2304.12150)

Box-averaged success can coexist with a large final field spread. For Starobinsky runs below the velocity-matched homogeneous threshold with $\delta\phi>3$, every successful run ended with a field range greater than one reduced Planck mass. The counts were 76/76 at $\pi$ rest, 273/273 at $2\pi$ rest, 107/107 at $2\pi$ moving, and 59/59 at $4\pi$ rest. The success label leaves open whether every part of the box is inflating.

We assume $a^{-4}$ dilution in drag-only. The production archives contain no time series of pre-inflation fluctuation energy to test that assumption. Moving-case scans cover only $\kappa=2\pi$. We interpolate boundaries from grids with 20 or 40 points per scan axis and treat differences of a few hundredths in $\phi_0$ as unresolved.

## What remains open

Would these maps survive in full numerical relativity with local gravity and three-dimensional initial data, and how far would the trends extend across potentials? Does the wavelength dependence of the quadratic shift have a simple physical cause? Which initial conditions occur naturally, and what fixes a probability measure on them? What happens before classical general relativity can be trusted?

## How this was developed with an AI

This project was carried out with two AI tools under my direction. I chose
the area (simulation and dynamical systems), decided every question of scope,
reviewed and locked the acceptance tests before any code existed, and
approved and committed each step myself.

A conversational assistant, Claude Sonnet 5.5 from Anthropic (used at medium
reasoning effort), helped me turn the assignment into a well-posed question.
It proposed the topic, searched and read the literature, drafted the plan, the
agent rules and the prompts, explained the equations to me, and reviewed the
results the coding agent reported. It also recomputed some quadratic-potential
boundaries with its own independent solver as a cross-check. When I asked what
it knew about the problem, it described the initial-conditions problem of
inflation, the main numerical-relativity studies, a reduced-model study and the
sceptical and supportive views, and it proposed the minimal comparison made
here. It told me early that the comparison is a follow-up to earlier
reduced-model work and not a new result.

A coding agent, the Codex CLI from OpenAI running the model Sol 6.2 (used at
high reasoning effort), wrote the code and the tests under the written rules
in AGENTS.md, one step at a time, against PLAN.md, with read-only tests, a log,
and git tags for each reviewed step. Model settings were adjusted at times
during the project; those named here are the ones in use at the end.

Several things were caught and corrected along the way. The rough analytic
thresholds in the plan were a little off from the measured ones. The first
large scan used solver tolerances that were too loose, which the plan's
constraint check exposed; tightening them fixed it without changing the
results. A bug in a stop rule was found and repaired. The assistant at first
overstated how much of the quadratic boundary shift the average-energy
argument explains, and corrected this once the wavelength dependence was
measured. Reading three of the papers in full (Bloomfield et al., Joana & Clesse,
Garfinkle et al.) narrowed the literature comparison: the Hubble-drag
mechanism applies to starts with velocity, the Starobinsky result
assumes a mean field on the plateau, and zero-velocity starts are
argued to favour inflation. The assistant's early hypothesis that Starobinsky inflation would be
more fragile was not supported by the data.

Limits of this process: the code, the text and the literature summaries were
produced with AI help and reviewed by me, so errors may remain; the
descriptions of East et al., Clough et al. and Goldwirth & Piran
come from other papers' accounts of them, and those of Linde and of the
review by Aurrekoetxea et al. from abstract-level information only, not from my own
reading.

## References

- East, Kleban, Linde, Senatore, "Beginning inflation in an inhomogeneous
  universe", JCAP 1609, 010 (2016), arXiv:1511.05143
- Clough, Lim, DiNunno, Fischler, Flauger, Paban, "Robustness of inflation
  to inhomogeneous initial conditions", JCAP 1709, 025 (2017),
  arXiv:1608.04408
- Joana, Clesse, "Inhomogeneous initial conditions for inflation: A
  wibbly-wobbly timey-wimey path to salvation", arXiv:2011.12190
- Bloomfield, Fitzpatrick, Hilbert, Kaiser, "A Bumpy Start to a Smooth Ride:
  Onset of Inflation amid Backreaction from Inhomogeneities",
  arXiv:1906.08651
- Linde, "On the problem of initial conditions for inflation", Found. Phys.
  48, 1246 (2018), arXiv:1710.04278
- Garfinkle, Ijjas, Steinhardt, "Initial conditions problem in
  cosmological inflation revisited", arXiv:2304.12150
- Aurrekoetxea, Clough, Lim, "Cosmology using numerical relativity",
  Living Rev. Relativ. 28, 5 (2025), arXiv:2409.01939
- Goldwirth, Piran, "Initial conditions for inflation", Phys. Rept. 214, 223
  (1992)
