# A clock held out of the source-shell calculation

At three stations in the six-owner Level 202 source, a static perfect-fluid description makes a prediction for the third clock from the first two. Two positive-pressure solutions give different predictions, although they agree on the supplied proper volume, boundary area and every causal comparison on the 98-event chart. Observers can test the difference by receiving the same two signed marks at calibrated clocks with surveyed stationary locations. The archived owners and the commissioned clock readers supply different parts of that experiment.

## The two order readings on the actual shell

We read the registered contacts on both mounted cuts and rebuilt every credited and every consulted parent through version 8 at all 15 surveyed owners. We checked the credited reconstruction against the deposited 135-event ancestry bitsets. The curved construction below preserves the direction of all 2,299 credited causal pairs and 2,454 incomparable pairs of the retained 98 events. Including consultations that supplied no new origin independently gives the same order on these 98 events. This test can discriminate. Across all 135 versions of the 15 stations it adds one comparison, from 1597173355 at version 6 to 1597173358 at version 8. The 98-event chart claims no result about that pair.

The four central version-8 tips cover 379 events at 110 owners. Comparing every address gives zero shared events and zero shared owners with this shell. The central chamber construction and shell metric therefore have separate measured domains. [Source chart](../chart98.json) · [Four complete central histories](../../../row_28/comoving_echo/shared_order/embedding/README.md)

## A held comparison inside a curved Einstein solution

Adopt the source chart’s assigned proper volume, area and length scale, zero cosmological term for this local comparison, static spherical symmetry and an isotropic fluid inside the chosen sphere. Write the spatial metric as
\(d\chi^2+S^2 d\Omega^2\) with \(S=\sin(\sqrt K\chi)/\sqrt K\). The spatial sectional curvature is \(K=5.74474822\times10^{-11}\) in inverse squared chart length units. For a stationary observer the metric clock reads \(d\tau=N(\chi)dt\). The time coordinate is a parameter of this reconstruction.

The spatial scalar curvature is \(6K\), hence the static Hamiltonian constraint gives \(\kappa\rho=3K\). In the static field equation the spatial Einstein tensor is
\[
G_{ij}=-K h_{ij}+(h_{ij}\Delta N-\nabla_i\nabla_j N)/N.
\]
Isotropy equates the radial and transverse Hessian eigenvalues, \(N''=N'S'/S\). Integration gives \(N=A+Bq\), where \(q=S'=\cos(\sqrt K\chi)\). In stereographic coordinates let \(u=(r/R)^2\); then \(q=(1-ku)/(1+ku)\) with \(R=114\) and \(k=1.86646911\times10^{-7}\). The pressure satisfies \(\kappa p=-K-2BKq/N\), and \((\rho+p)N\) is constant as required by hydrostatic balance. At the boundary each example requires support or an appropriate continuation. The smooth cutoff outside the ball certifies causal comparisons. Exterior stress is unspecified.

Place the stationary hands at the radii of the sender 1597173349, first receiver 1597173354 and held receiver 1597173357 in their respective version-zero chart records. This is a testable station hypothesis. A common mark spacing gives relative clock readings \(R_n=N_n/N_s,\ R_h=N_h/N_s\) when the gains are equal and the travel time to each station stays fixed between the two marks. The unknown offset and slope cancel:
\[
 R_h-1 = W(R_n-1), \qquad
 W=\frac{(u_h-u_s)(1+k u_n)}{(u_n-u_s)(1+k u_h)}
   =-0.9187951879.
\]
The third hand is absent when calculating the first rate ratio. Lean checks the finite elimination of the lapse coefficients and the stable radial weight. The differential argument above supplies the physical premises. [ThreeClocks.lean](ThreeClocks.lean)

Take \(N=1+\beta(1-q)\). Both interiors have \(0<p<\rho\) over the entire ball. With a smooth cutoff replacing \(u\) by a function bounded between 0 and 4 outside the ball, the global spatial factor lies in \([C/(1+4k),C]\), and the global lapse in \([1,1+8\beta k/(1+4k)]\). Comparing those extrema against each chart separation certifies a timelike straight path for every credited pair and excludes even an exterior causal shortcut for every incomparable pair. The smallest strict slacks are 0.170 and 0.659 chart units.

| Interior | Central pressure / density | First clock relative to sender, ppb | Held clock relative to sender, ppb |
|---|---:|---:|---:|
| \(\beta=1\) | 1/3 | +87.3143 | −80.2239 |
| \(\beta=3/2\) | 2/3 | +130.9714 | −120.3359 |

The held predictions differ by **40.1119 parts per billion**. A total half-error below 20.0559 ppb would separate their predicted intervals at the held hand for this fixed geometry. This would require independent control of the geometry, proper gains, motion and signal routes to that precision.

## Existing detector and controls

We decoded the previously commissioned two-gap phase counts for all three stations again, using the observed signed-mark spacings and the original simultaneous 99% coverage bound. Applying the held relation to the two reference clocks gives a predicted held fractional offset of −2.667 to +2.594 ppm. The held counter reads −2.858 to +2.868 ppm. Both fluid predictions fit this calibration. Changing only the emitting hand, only the first hand in either direction, or both receiving hands by 25 ppm yields four disjoint predictions and held readings. These are working controls for ordinary clock errors masquerading as this metric signal. [Raw detector records](../../paired_clock_chart/receipt.json) · [Recomputed intervals](readings.json)

The original terminal hands at those three owners each recorded 98 outward and 182 corrected pulses. The signed-mark exposures occurred on a separately commissioned field-and-clock replay. Even at the sender the stock terminal hand and the marked signal use different seams. The chart puts all three version-one records at changed radii. Linking the physical hands at the two marks to fixed or independently ranged positions and proper gain remains open. The present data establish a held test of the perfect-fluid family and its domain. They leave the material stress and the physical metric on this ball unresolved.

## Replay

From the research repository root run

```sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_26.shell_mass.observer_metric.measure
```

Add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"` to reread and compare the two pinned cut samples. Run `lake env lean -j1 ../model/candidate_laws/reciprocal_seam/openwave/row_26/shell_mass/observer_metric/ThreeClocks.lean` from `Lean/` to check the algebra.
