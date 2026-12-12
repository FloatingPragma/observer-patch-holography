# Can two spectral lines distinguish the vacuum rates?

A telescope records how two spectral lines shift on the same clock. Suppose one source has redshift 0.934 and the other 4. Multiply the second velocity drift by 0.39755352 and subtract it from the first. On the flat dust and constant vacuum interpretation of the DESI distances, this comparison is **4.4098 to 4.4134 cm/s per decade** for the Level 202 horizon rate and **4.4500 to 4.4536** for the fixed Planck reference rate. Each prediction allows a different matter fraction and acoustic ruler. The ranges separate even with an absolute error of 0.013 cm/s per decade on each line.

These are forecasts for a calibrated comoving receiver. DESI measured the positions of the acoustic feature in a survey, not the two drifts. The comparison separates two fixed numerical rates. Flat ΛCDM with its vacuum rate free includes the Level 202 rate and gives identical readings at identical parameters.

[Design and prior knowledge](DESIGN.md) · [Distance bounds](projection.json) · [Two-line comparison](two-lines.json) · [Finite error proof](TwoLines.lean) · [Clock alternatives](../layer2_predictions/REPEATED_EPOCH.md)

## What the distance records allow

A survey team compares angular separations and wavelength differences between pairs. Its published compression gives thirteen measurements in units of one acoustic ruler $r_d$. The second analysis replaces the last pair by a measurement using more of the forest correlation. The two versions share observations. Use the published covariance of each, including zero cross-covariance of that pair with the galaxy block. The 95% region in each calculation covers the vector of true means under the Gaussian measurement model. It makes no allowance for errors in the physical conversion.

| Data reduction | Matter fraction | $H_Λ r_d$ in km/s | $r_d$ at the Level 202 rate in Mpc | Redshift when acceleration begins |
| --- | ---: | ---: | ---: | ---: |
| [DESI DR2 II](https://arxiv.org/abs/2503.14738) | 0.26908–0.32924 | 8113–8893 | 146.80–160.90 | 0.597–0.758 |
| [DR2 IV forest replacement](https://arxiv.org/abs/2607.27410) | 0.27880–0.32686 | 8136–8762 | 147.21–158.53 | 0.602–0.730 |

Each column encloses a projection. Endpoints in different columns need not occur together. With the replacement, the lower edge of the required ruler lies between 147.2189 and 147.2296 Mpc. The supplied fiducial 147.05 Mpc misses by about **0.17 to 0.18 Mpc**. Fixing the Planck reference vacuum rate instead allows 147.05 Mpc in both reductions. The [fixed-ruler fit](../../../../../../code/cosmology/level202_screen/BAO_LCDM.md#can-changing-the-matter-fraction-rescue-a-fixed-vacuum-rate) gives explicit admissible points. This sensitivity to calibration prevents a finding that the acoustic data favour OPH over ΛCDM. A physical prediction of the ruler with its own uncertainty would test the combination. The level was selected using distances and stellar ages. The common band admits only 202 on that discrete grid.

### How to enclose all matter fractions

Write $x=1+z$, $m=Ω_m$, $E^2=1+m(x^3-1)$ and $A=c/(H_0r_d)$. In the assumed flat history, the mean vector is $A f(m)$ with radial entries $1/E$, transverse entries $I=∫_0^z du/E(u)$ and the low redshift isotropic entry $(zI^2/E)^{1/3}$. Then $H_Λr_d=c√{1-m}/A$ and $1+z_{acc}=[2(1-m)/m]^{1/3}$ from dust dilution and constant vacuum. This branch assumes the usual spectral redshift and distance relations. It neglects radiation and spatial curvature. A reciprocal change of $H_Λ$ and $r_d$ preserves every predicted distance at fixed $m$.

Let $W$ be the inverse Cholesky factor of the observation covariance, $y$ the reported vector and $R^2=22.36203249$ the 95% quantile for 13 coordinates. Test $‖W(y-A f)‖≤R$. The first coordinate bounds $A$ above by $(y_0+Rσ_0)(1+z_0)^{3/2}/z_0$, since the dust-only integrand at the endpoint bounds all integrands below. In each interval of $m$ the two endpoint shapes enclose every entry by monotonicity. With their midpoint $g$ and padded half-width $d$, enlarge $R$ by $A_{max}‖|W|d‖$ and a rounding guard. The triangle inequality makes this a necessary condition for any point in the interval.

Project $Wy$ along $Wg$ to get the best amplitude. Subtract the squared perpendicular residual from the enlarged squared radius. A negative remainder excludes this interval. Otherwise its square root divided by $‖Wg‖$ gives the half-width in amplitude. Bisect surviving intervals to width $2^{-16}$. This covers the endpoints 0 and 1 as well as the interior. For checks inside the region use a smaller radius at each left endpoint. Separate adaptive integration checks four witnesses per reduction, within 0.00007 in matter fraction and 1 km/s in product of the outer limits.

[The projection](project.py) uses composite Simpson quadrature on 512 subintervals. For $p=1-m+mx^3$, the ratios $p'/p,p''/p,p'''/p$ are bounded by $3/x,6/x^2,6/x^3$. Differentiating $p^{-1/2}$ four times bounds the absolute fourth derivative by 1300 on $x≥1$. Thus the integral error is at most $1300 z(z/512)^4/180 < 8×10^{-9}$ through 2.33. At 0.295, $I≥z/E(z)$ bounds the derivative of the isotropic term with respect to $I$ by $2(1+z)^{1/2}/3<1$. The shape padding is $2×10^{-8}$. The computation uses double precision with outward margins, without a formal floating-point proof. The [cross-check](test_acoustic_scale.py) uses a different parameter, adaptive quadrature and fixed-product minimization. The planted comparison recovers the injected sky. Increasing just its first distance by half excludes the entire family.

## An observation independent of the acoustic ruler

Two wave crests on the same comoving path give $dt_e/dt_o=1/x$. Differentiate $x=a(t_o)/a(t_e)$ on the receiver clock. The velocity drift, scaled by ten Julian years $T$, is
$$
V(z)=cT\dot z/x=cT H_Λ(1-E/x)/√{1-m}.
$$
This is a [first derivative](https://academic.oup.com/mnras/article/518/2/2853/6823708). A finite baseline needs the higher-order error included. For the screen, the separate DR2 ranges are 1.999 to 3.052 at 0.934 and −6.072 to −3.418 at 4, in cm/s per decade. At 2.33 admissible witnesses give both signs. The high-redshift drift uses an extrapolation of the same history beyond the survey.

The derivative of $V$ with respect to $m$ is $cT H_Λ(1-x^2/E)/(2(1-m)^{3/2})$. It is negative at both sources, since $E≤x^{3/2}<x^2$. Take the ratio of those derivatives at the reference fraction 0.3153 as the fixed weight $k$. The first-order sensitivity of $V_1-kV_2$ to matter vanishes there. [The comparison](contrast.py) encloses the whole fraction band in 8192 intervals by opposite endpoint bounds, so the forecast does not rely on a first-order expansion in matter. It uses the unrounded weight. The displayed weight changes the comparison by less than $4×10^{-8}$ cm/s per decade.

With unit weight the two predicted bands overlap. Equal rates coincide. The weighted comparison keeps $(1-k)$ times a common additive error. Every contribution from clock calibration, source acceleration, peculiar motion, model error and line identification must fit in the stated error budget for the separation to hold. An error $e$ per line widens either band by $(1+k)e$. [Lean](TwoLines.lean) checks the enclosure rule, the common bias and the disjointness at $e=0.013$ given the numerical envelopes. The numerical projection, astronomical assumptions and practical sensitivity are outside that proof.

## What this establishes for OW-28

On the [horizon theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32), the supplied level and calibrated area per cell set $A_H$, yielding $Λ=12π/A_H$ and $H_Λ=c√{Λ/3}=55.26745$ km/s/Mpc. The comparison uses the central calibration in [model/cosmology.py](../../../../../cosmology.py). The reference holds $67.4√{1-0.3153}=55.77121$ fixed and does not represent the full [Planck uncertainty](https://arxiv.org/abs/1807.06209). A reading outside the widened interval challenges that branch under the assumed history and survey region. The same law must establish the horizon identity, de Sitter area and clock, and the transfer to a survey's spectral and distance standards. This test supplies no native horizon measurement. OW-28 is Open.

Run from the repository root with NumPy, SciPy and pytest. The checks preserve both receipts. Explicit `--create` on each script writes a missing receipt exclusively.

```sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/acoustic_scale
python -B "$d/project.py"
python -B "$d/contrast.py"
python -B -m pytest -q "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/TwoLines.lean")
```
