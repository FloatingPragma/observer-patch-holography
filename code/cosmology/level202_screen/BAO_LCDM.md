# Level 202 against galaxy distances and growth

A galaxy survey compares two distances to a common acoustic scale. The radial reading is $D_H/r_d=c/[H(z)r_d]$. The transverse reading $D_M/r_d$ integrates $c/H$ in a flat geometry. The isotropic estimator uses $D_V/r_d=[z(D_M/r_d)^2(D_H/r_d)]^{1/3}$. The calculation compares all thirteen readings and uses their covariance. The standard flat background uses pressureless matter and a constant vacuum term. Radiation is omitted over the tested redshift interval 0.295–2.33. [DESI DR2 distances and their likelihood](https://arxiv.org/html/2503.14738v3#S3.T4)

The fixed OPH case uses the calibrated whole-horizon interpretation of Level 202, giving $H_\Lambda=55.26745$ km/s/Mpc. It takes $\Omega_{m0}=0.3153$ from Planck and gives $H_0=66.7912$. The Planck comparison uses the same matter fraction and $H_0=67.4$. For both fixed curves, use DESI’s fiducial $r_d=147.05$ Mpc. The model does not supply its own sound ruler or an independently measured matter fraction. The Level 202 architecture was selected using a broad BAO and stellar-age band. [OPH horizon calculation](../../../model/README.md#cosmological-carrier-and-calibrated-postdictions) · [Planck parameter fit](https://arxiv.org/abs/1807.06209)

| Model | DR2 BAO χ² | DR2 distances with the improved Lyα pair χ² |
| --- | ---: | ---: |
| OPH horizon branch, fixed ruler | 66.01 | 65.73 |
| Planck flat ΛCDM, same ruler | 29.23 | 29.42 |
| Flat ΛCDM, both matter share and $H_0r_d$ fitted to these data | 10.27 | 12.69 |
| OPH or Planck shape, one fitted $H_0r_d$ | 14.28 | 15.65 |
| Flat matter-only CDM, one fitted $H_0r_d$ | 1,420.18 | 1,698.29 |

For the improved comparison, replace the two high-redshift entries in the original DR2 likelihood with $D_H/r_d=8.600\pm0.066$ and $D_M/r_d=39.32\pm0.33$ at $z=2.33$, with correlation 0.225. The replacement retains zero cross-covariance with galaxy BAO. The two columns reuse the same galaxy data and use alternative treatments of overlapping forest data. The combined fits therefore remain separate. Marginal error bars are for individual plotted points. The statistic uses the full distance covariance. These numbers compare the named fixed predictions and fitted controls. Neither the χ² difference nor a marginal plot alone gives a joint cosmological significance for the OPH framework. [Improved DESI Lyα measurements, Eq. 26](https://arxiv.org/html/2607.27410#S5.SS3) · [Measured vector, calibration and fits](runtime/level202_bao.json)

The fixed OPH prediction has more comoving distance per acoustic scale than the Planck curve at the same redshift. The lowest redshift distance measurements drive much of its extra residual. One free scale $H_0r_d$ moves both curves onto exactly the same shape because they share $\Omega_{m0}$. The fit is a diagnostic of this degeneracy. A sound ruler determined on the same OPH law would predict a point on it. A flat universe containing only dust fails even if its ruler and rate are unconstrained. An independent ruler-free test of continuously nonaccelerating expansion uses distance inequalities and the same published covariance. [Distance-inequality test](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/interval_echo/openwave/row_28_acceleration/README.md)

## Which distance measurement could distinguish the two mechanisms?

At six DR2 redshifts observers report both a transverse and a radial acoustic distance. For a specified expansion shape let $F(z)=E(z)\int_0^z du/E(u)$, where $E=H/H_0$ on the flat branch. Test the linear residual $(D_M/r_d)-F(z)(D_H/r_d)$ in every paired bin. Both the sound ruler and the overall expansion rate cancel in the prediction. Applying this linear transformation to the full published covariance gives **χ² = 6.80 for six contrasts** for the conditional OPH background and for the Planck flat ΛCDM background at their shared matter fraction of 0.3153. A flat matter-only control gives **406.99**. The calculation uses the original DR2 likelihood and fits no parameters to these six comparisons. The supplied matter fraction and the use of survey distance estimates are part of this retrospective comparison. [Measured vector, projected covariance and calculation](runtime/level202_bao.json) · [DESI data](https://arxiv.org/abs/2503.14738)

For OPH to distinguish itself on this measurement, the repair mechanism must predict a different redshift dependence from records available to late observers, for example by fixing the evolution of the independently normalized gravitating matter and its signal frequencies. Changing a common distance scale leaves all six predictions invariant. Matching a locally measured source energy to gravity by itself does not supply its cosmic abundance or the past redshift history. [Native angle and line comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam/cosmology/layer2_bao/README.md)

## Expansion and clumping are different readings

For the flat dust-plus-vacuum branch, $\ddot a/(aH^2)=1-3\Omega_m(z)/2$. At the supplied matter fraction it changes sign at $z=0.632$. The same equation predicts deceleration at all redshifts for a flat matter-only universe. The two fixed curves share their dimensionless acceleration by construction. Dimensional acceleration also contains $H^2$.

For density fluctuations, take the growing mode of the standard general-relativistic pressureless perturbation equation. Normalize $D(a=1)=1$ and supply Planck’s $\sigma_8=0.811$. The two fixed curves then share $D(a)$ and $f=d\ln D/d\ln a$. The approximation gives $f\sigma_8=0.4445$ at $z=0.07$. DESI’s nearby density and velocity correlations give $0.4497\pm0.0548$. An integral formula and an independently solved differential equation agree on the reported growth values. The OPH receiver would need a calibrated matter-density and velocity readout or a finite implication to those same correlation functions to turn this benchmark into an independent test of its material law. [DESI peculiar-velocity measurements](https://arxiv.org/abs/2512.03230) · [Calculation](level202_bao.py)

From the repository root, use Python with NumPy, SciPy and Matplotlib.

```sh
PYTHONPATH=. python3 -B code/cosmology/level202_screen/level202_bao.py
PYTHONPATH=. python3 -B code/cosmology/level202_screen/level202_bao_figure.py code/cosmology/level202_screen/runtime/level202_bao.json /tmp
```

## A test without an acoustic ruler, an input Hubble constant or a CMB calibration

A survey compares how one acoustic feature spans an angle and a redshift interval. In flat expanding FLRW geometry define $F=D_M/D_H$. If the scale factor never accelerated from emission to reception, $H(z)/(1+z)$ is nondecreasing in redshift, so integration gives $F(z)\ge(1+z)\log(1+z)$. A coasting universe attains equality. For each of DESI's six paired bins form the linear contrast $(1+z)\log(1+z)D_H/r_d-D_M/r_d$. Positive values favour acceleration somewhere on that interval. Use its published covariance, including the radial–transverse correlation. The largest positive contrast is $0.92869\pm0.34750$ at $z=0.934$. The one-sided Gaussian tail times six is 0.02259, a conservative bound for searching these six bins. This is evidence about the sign of expansion acceleration under flatness and the usual spectral-redshift and fixed-comoving-ruler interpretations. Independent work also tests the sign with directional and isotropic BAO statistics. [DESI DR2](https://arxiv.org/abs/2503.14738) · [Herold, Addison and Riess](https://arxiv.org/abs/2610.40785) · [Sutherland](https://arxiv.org/abs/1105.3838)

A second comparison asks what absolute scale those observers could infer on the more specific flat dust-plus-constant-vacuum history. Write $H(z)^2=H_\Lambda^2[1+\mu(1+z)^3]$. Let $k$ be the radial acoustic reading at the lowest available paired redshift divided by that at the highest. For $x_i=(1+z_i)^3$ the standard radial light relation gives

$$\mu=\frac{k^2-1}{x_2-k^2x_1}.$$

Neither $H_0$ nor the length of the common acoustic ruler enters. A Gaussian interval for the linear contrast between the two raw measurements gives the range of $k$ by Fieller inversion. At $z=0.51$ and $2.33$, the nominal $k=2.53291$ gives $\mu=0.36500$. The conditional Level 202 horizon rate then predicts **77.70, 91.17 and 106.12 km/s/Mpc** through the three retained galaxy age-fit windows. The observed window rates are 88.48, 119.45 and 108.28. The shape calibration uses the acoustic data only. The absolute stellar clock calibration and the reconstructed selection of the 53 spectral sub-bins enter the comparison. [Galaxy measurements and correlation matrix](https://arxiv.org/abs/2511.02730) · [Age-window reconstruction](README.md)

Conversely the average of the three observed rates fixes a dimensional scale, yielding $H_\Lambda=63.55$ km/s/Mpc on this branch. The conservative joint 95% interval is **39.03–90.97 km/s/Mpc** (rounded outwards). Allocate 2.5% error probability to the radial ratio and 2.5% to the equally weighted clock mean, using the full published within-clock covariance. The union bound does not assume independence between the two surveys. Enclose the mean clock response on the full allowed $\mu$ interval by bounding each age difference over consecutive retained bins before applying its signed regression coefficient. This interval assumes Gaussian published errors, a common ruler, usual light propagation and spectral redshifts, flat dust plus constant vacuum, and the stated stellar-age response. Replacing the last radial datum with DESI's combined forest result gives 39.07–90.05 km/s/Mpc. Both analyses reuse the galaxies and are alternatives. [Updated forest comparison](https://arxiv.org/abs/2607.27410) · [Runnable inference](ruler_free_vacuum.py) · [All readings and controls](runtime/ruler_free_vacuum.json)

The interval includes 55.27 km/s/Mpc for the conditional Level 202 screen and the Planck flat-model benchmark near 55.8. It excludes the adjacent screen levels on the same calibration. BAO and age data entered the selection of Level 202, so this is a retrospective check. The astronomical measurements show which observations the candidate law would have to predict. They supply no evidence that the finite area accessible to a Reciprocal Seam observer is a physical horizon, or that OPH outperforms ΛCDM on these data.

For the first galaxy age window the source prints a D4000 slope of −0.426 in §3.3 and −0.462 in Figure 5. The replay uses the plotted fit. Multiplying each published rate by $(1+z)$ and its absolute fitted slope recovers the common calibration to rounding in all three windows. [Loubser et al., §3.3 and Figure 5](https://arxiv.org/html/2511.02730v1#S3.SS3)

## What do the radial distances predict if the Planck parameters are free?

Take the two endpoint radial acoustic readings at redshifts 0.510 and 2.330. Can they predict the four readings in between? Write $R=D_H/r_d$ and $x=(1+z)^3$. In a flat pressureless-matter plus constant-vacuum background, $R^{-2}=a+bx$, with $a=(H_\Lambda r_d/c)^2$ and $b\ge0$. For a redshift between the endpoints, interpolate the two measured inverse squares linearly in $x$, then take the inverse square root. This comparison supplies neither a matter fraction, a Hubble constant nor a sound horizon. It assumes the common comoving ruler and the usual radial distance relation used to extract the survey distances. The data were public before the test was designed. [DESI DR2 distance release](https://arxiv.org/abs/2503.14738) · [Input hashes, bounds and controls](runtime/radial_ruler.json)

| Interior redshift | Predicted $D_H/r_d$ from endpoints | DESI $D_H/r_d$ |
| ---: | ---: | ---: |
| 0.706 | 19.58 | 19.46 |
| 0.934 | 17.21 | 17.64 |
| 1.321 | 13.92 | 14.18 |
| 1.484 | 12.79 | 12.82 |

Give the six original radial readings simultaneous Gaussian error bands using Bonferroni's inequality. Transform each positive band into two linear bounds on $a+bx$. Their common intersection is nonempty, so a single expansion history passes this 95% test at all six redshifts. Its projection gives **7,441–10,257 km/s** for $H_\Lambda r_d$, rounded outward. The projection has at least 95% coverage on the assumed branch and accommodates correlations among the bins. An injected 20% increase confined to the third bin of a synthetic affine history makes the intersection empty at the same experimental uncertainties. [Reproduce the calculation](radial_ruler.py)

The distance data constrain a product. Any positive proposed vacuum rate can produce the same readings by taking $r_d=c\sqrt a/H_\Lambda$ and $\Omega_m=b/(a+b)$. This equality holds over the whole positive parameter family. The conditional Level 202 rate of 55.26745 km/s/Mpc turns the product into a **134.65–185.59 Mpc** acoustic ruler. Replacing the last pair with the overlapping improved forest analysis yields **136.94–178.51 Mpc**. These intervals are alternatives. An independently derived OPH ruler outside the applicable interval would challenge this combination of screen calibration and expansion law. Deciding between the mechanisms also requires a distinct prediction for an observer comparison. An exact choice of screen level alone cannot settle it. [Forest measurement](https://arxiv.org/abs/2607.27410) · [Level-selection and calibration history](LEVEL_CHECKS.md)

## Can changing the matter fraction rescue a fixed vacuum rate?

Hold the survey's fiducial acoustic ruler at 147.05 Mpc and allow every nonnegative dust density at a fixed positive vacuum rate. On this flat branch the radial distance in ruler units is proportional to `sqrt((1−Ωm)/(1+Ωm[(1+z)³−1]))`. It decreases with the matter fraction at every redshift. Its integral gives the transverse distance and their weighted geometric mean gives the isotropic reading. The survey therefore supplies thirteen comparisons of the same matter fraction. A fixed ruler here is a supplied calibration. [DESI DR2 likelihood](https://arxiv.org/abs/2503.14738)

| Fixed vacuum rate in km/s/Mpc | Original DR2, fitted Ωm and χ² | With the alternative forest pair, fitted Ωm and χ² |
| --- | --- | --- |
| Level 202 horizon calibration, 55.26745 | 0.32751 and 21.59 | 0.32699 and 22.97 |
| Vacuum rate implied by the Planck reference, 55.77121 | 0.32154 and 17.70 | 0.32112 and 18.89 |

Test whether the full curve ever enters the Gaussian 95% confidence ellipsoid for the thirteen distance means. Its threshold is 22.3620 using thirteen coordinates and the published covariance. This inversion gives a conservative test when the matter fraction can vary. On original DR2, both curves have an explicit point inside. Substituting the overlapping forest analysis puts the entire Level 202 curve outside. Monotone lower and upper integration sums and a covering of the full matter interval by 37 subintervals give χ² ≥ 22.3771 on that curve. The Planck-rate curve has an explicit point inside on both likelihoods. The coverage is per likelihood under the stated Gaussian errors and the assumed zero galaxy–forest cross-covariance. The two analyses reuse the same galaxies. [Alternative forest data](https://arxiv.org/html/2607.27410#S5.SS3) · [Reproduce from the repository root with Python](fixed_vacuum_bao.py) · [Input digests, fitted fractions, interval bounds and control](runtime/fixed_vacuum_bao.json)

Allowing the matter density to vary removes much of the residual attributed to the fixed horizon number. With a free ruler, multiplying the vacuum rate and dividing the ruler by the same factor leaves every predicted distance unchanged at fixed matter fraction. To distinguish the repair mechanism, observers need an independent ruler or a different, derived redshift dependence. Neither survey analysis measures the area of the horizon of a Reciprocal Seam observer.
