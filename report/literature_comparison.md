# Comparison with the literature

| Trend | Status | Evidence | Paper |
|---|---|---|---|
| Large-field inflation tolerates large gradients | reproduced | fig4_kappa_check.png summary_E.json#/4pi/quadratic/rest | arXiv:1608.04408 |
| Sub-Hubble inhomogeneity dilutes before inflation | not comparable | fig3b_diagnostics.png summary_D.json#/quadratic/rest/by_kappa_eff/>1 | arXiv:1906.08651 |
| Starobinsky inflation starts despite sub-Hubble and Hubble-sized fluctuations | reproduced | fig2_efold_maps.png summary_D.json#/starobinsky | arXiv:2011.12190 |
| Hubble drag explains the change in e-folds | reproduced | fig3_drag_vs_full.png summary_D.json#/quadratic/moving | arXiv:1906.08651 |

## Notes

### Large-field inflation

On the quadratic rest grids, over sampled amplitudes from \(\delta\phi=0\) to \(10\), the maximum \(N_{\rm inf}=60\) boundary was \(\phi_0=15.374961\), \(15.404909\), and \(15.406240\) at \(\delta\phi=0\), \(1.538462\), and \(2.631579\) for \(\kappa=\pi,2\pi,4\pi\), respectively.
All 1,680 runs above the largest of these boundaries succeeded, with 280, 1,120, and 280 successes at the three wavelengths, respectively, and the same runs also cleared the additional \(0.05\) margin in \(\phi_0\).
At \(\delta\phi=10\) the boundaries shifted by \(-1.622829\), \(-1.397660\), and \(-1.248698\) relative to zero amplitude.
The boundaries and counts are in the `large_field` and `large_field_global_cutoff` keys of [summary_F.json](../data/summary_F.json), computed from the saved `scan_full_*.npz` and `scan_kappa_*.npz` files. [East et al.](https://arxiv.org/abs/1511.05143), [Bloomfield et al.](https://arxiv.org/abs/1906.08651)

### Sub-Hubble dilution

The saved scans have no pre-inflation fluctuation-energy time series, and agreement in the initial \(\kappa_{\rm eff}>1\) bin is consistent with the drag-only model's assumed \(a^{-4}\) dilution without testing the rate of that dilution.
In order of agreement, disagreement, and label-only disagreement, the counts were \((140,0,0)\) and \((117,23,4)\) for quadratic and Starobinsky rest at \(\pi\), \((556,4,4)\) and \((140,0,0)\) for quadratic rest and moving at \(2\pi\), \((527,33,9)\) and \((116,24,2)\) for Starobinsky rest and moving at \(2\pi\), and \((140,0,0)\) for each potential at rest at \(4\pi\). [summary_D.json](../data/summary_D.json), [summary_E.json](../data/summary_E.json), [summary_F.json, `kappa_eff_gt_1`](../data/summary_F.json)
Of the 80 Starobinsky disagreements, 65 had matching labels and differed by at least 2 e-folds, while 15 differed in label. [summary_F.json, `kappa_eff_gt_1`](../data/summary_F.json)
The Step B free-field slope of \(-4.00002\) at \(\kappa_{\rm eff}=20\) and \(V=0\) validates the full solver in that limit independently of the production scans. [Step B log](../LOG.md), [Step B validation data](../data/step_B_validation.npz), [Joana & Clesse](https://arxiv.org/abs/2011.12190)

### Starobinsky plateau

At or above the velocity-matched homogeneous thresholds \(\phi_0=5.410405,5.416745,6.132560,5.410405\), all full-model runs succeeded, with counts of 280/280 at \(\pi\) rest, 1,120/1,120 at \(2\pi\) rest, 220/220 at \(2\pi\) moving, and 280/280 at \(4\pi\) rest.
Below those thresholds, the success fractions among runs with \(\delta\phi>3\) were 76/84, 273/336, 107/126, and 59/84 in the same order, and those large-amplitude runs accounted for 76/78, 273/279, 107/115, and 59/59 of the successes below threshold.
Each of those large-amplitude successes ended with \(\phi_{\max,\rm end}-\phi_{\min,\rm end}>1\,M_{\rm Pl}\) (76/76, 273/273, 107/107, and 59/59), so success below threshold came with a large spread of final field values inside the box.
The shared expansion rate may drive that success, and those below-threshold cases lie outside the plateau regime compared with Joana & Clesse. [summary_F.json, `plateau`, from `scan_full_*.npz` and `scan_kappa_*.npz`](../data/summary_F.json), [Joana & Clesse](https://arxiv.org/abs/2011.12190)

### Hubble drag

For moving starts at \(\kappa=2\pi\), the \(N_{\rm inf}=60\) boundary pairs \((b_{\rm full},b_{\rm drag})\) at \(\delta\phi=0,1,2,3,4,5,10\) were \((16.108401,16.108401)\), \((15.913813,15.928150)\), \((15.726681,15.770353)\), \((15.598849,15.678580)\), \((15.474964,15.622308)\), \((15.327906,15.584554)\), \((14.046710,15.498175)\) for quadratic and \((6.132560,6.132560)\), \((5.910984,5.950003)\), \((5.727718,5.792984)\), \((5.566046,5.699582)\), \((5.096951,5.645421)\), \((4.358146,5.610352)\), \((\text{no crossing},5.522889)\) for Starobinsky.
In these starts with velocity, the case addressed by Bloomfield et al., the largest saved amplitudes with a boundary gap under \(0.1\) in \(\phi_0\) were \(3.157895\) for quadratic and \(2.631579\) for Starobinsky, and above those amplitudes the drag-only boundary failed to follow the full boundary.
The drag-only fraction of the full boundary shift, \((b_{\rm drag}(0)-b_{\rm drag}(\delta\phi))/(b_{\rm full}(0)-b_{\rm full}(\delta\phi))\), was \(0.926324,0.885592,0.843528,0.767390,0.671173,0.295983\) for quadratic at \(\delta\phi=1,2,3,4,5,10\) and \(0.823900,0.838787,0.764285,0.470389,0.294299\) for Starobinsky at \(1,2,3,4,5\), with the Starobinsky fraction omitted at \(10\) because all full-model moving runs reached 90 e-folds.
From rest at \(2\pi\), the largest drag-only shifts were \(-0.015371\) for quadratic at \(\delta\phi=0.512821\) and \(+0.002207\) for Starobinsky at \(10\), whereas the full-model quadratic boundary decreased by \(1.397660\) at \(10\) (a drag-to-full shift ratio of \(0.010998\)) and the full-model Starobinsky boundary moved by \(-1.267606\) at the largest sampled amplitude with a crossing, \(5.128205\), leaving the ratio undefined at \(10\) and the large rest-case shifts unexplained by drag. [summary_F.json, `drag_boundaries`, from `scan_full_*.npz` and `scan_drag_*.npz`](../data/summary_F.json), [Bloomfield et al.](https://arxiv.org/abs/1906.08651)

## Differences between our model and the papers

We evolve a classical scalar field in one spatial dimension. East, Clough, and Joana & Clesse use numerical relativity in three spatial dimensions and time, and Bloomfield uses a Hartree approximation with quantum fluctuations. Our model uses a single shared expansion rate, has no local gravity, and cannot form black holes.

We use quadratic and Starobinsky potentials, while Bloomfield uses a quartic potential. Our success threshold is 60 e-folds and Bloomfield's is 65. Our initial amplitudes reach \(\delta\phi=10\,M_{\rm Pl}\), well beyond the small-amplitude regime of a perturbative treatment. We vary the initial amplitude \(\delta\phi\) and wavelength parameter \(\kappa\), while the papers vary the initial inhomogeneity spectrum and initial field velocity \(\dot\phi_0\). The comparison is qualitative.
