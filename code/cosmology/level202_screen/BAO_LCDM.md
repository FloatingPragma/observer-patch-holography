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

The fixed OPH prediction has more comoving distance per acoustic scale than the Planck curve at the same redshift. The lowest redshift distance measurements drive much of its extra residual. One free scale $H_0r_d$ moves both curves onto exactly the same shape because they share $\Omega_{m0}$. The fit is a diagnostic of this degeneracy. A sound ruler determined on the same OPH law would predict a point on it. A flat universe containing only dust fails even if its ruler and rate are unconstrained. An independent ruler-free test of continuously nonaccelerating expansion uses distance inequalities and the same published covariance. [Distance-inequality test](../../../model/candidate_laws/interval_echo/openwave/row_28_acceleration/README.md)

## Which distance measurement could distinguish the two mechanisms?

At six DR2 redshifts observers report both a transverse and a radial acoustic distance. For a specified expansion shape let $F(z)=E(z)\int_0^z du/E(u)$, where $E=H/H_0$ on the flat branch. Test the linear residual $(D_M/r_d)-F(z)(D_H/r_d)$ in every paired bin. Both the sound ruler and the overall expansion rate cancel in the prediction. Applying this linear transformation to the full published covariance gives **χ² = 6.80 for six contrasts** for the conditional OPH background and for the Planck flat ΛCDM background at their shared matter fraction of 0.3153. A flat matter-only control gives **406.99**. The calculation uses the original DR2 likelihood and fits no parameters to these six comparisons. The supplied matter fraction and the use of survey distance estimates are part of this retrospective comparison. [Measured vector, projected covariance and calculation](runtime/level202_bao.json) · [DESI data](https://arxiv.org/abs/2503.14738)

For OPH to distinguish itself on this measurement, the repair mechanism must predict a different redshift dependence from records available to late observers, for example by fixing the evolution of the independently normalized gravitating matter and its signal frequencies. Changing a common distance scale leaves all six predictions invariant. Matching a locally measured source energy to gravity by itself does not supply its cosmic abundance or the past redshift history. [Native angle and line comparison](../../../model/candidate_laws/reciprocal_seam/cosmology/layer2_bao/README.md)

## Expansion and clumping are different readings

For the flat dust-plus-vacuum branch, $\ddot a/(aH^2)=1-3\Omega_m(z)/2$. At the supplied matter fraction it changes sign at $z=0.632$. The same equation predicts deceleration at all redshifts for a flat matter-only universe. The two fixed curves share their dimensionless acceleration by construction. Dimensional acceleration also contains $H^2$.

For density fluctuations, take the growing mode of the standard general-relativistic pressureless perturbation equation. Normalize $D(a=1)=1$ and supply Planck’s $\sigma_8=0.811$. The two fixed curves then share $D(a)$ and $f=d\ln D/d\ln a$. The approximation gives $f\sigma_8=0.4445$ at $z=0.07$. DESI’s nearby density and velocity correlations give $0.4497\pm0.0548$. An integral formula and an independently solved differential equation agree on the reported growth values. The OPH receiver would need a calibrated matter-density and velocity readout or a finite implication to those same correlation functions to turn this benchmark into an independent test of its material law. [DESI peculiar-velocity measurements](https://arxiv.org/abs/2512.03230) · [Calculation](level202_bao.py)

From the repository root, use Python with NumPy, SciPy and Matplotlib.

```sh
PYTHONPATH=. python3 -B code/cosmology/level202_screen/level202_bao.py
PYTHONPATH=. python3 -B code/cosmology/level202_screen/level202_bao_figure.py code/cosmology/level202_screen/runtime/level202_bao.json /tmp
```
