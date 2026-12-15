# Can the signed beam comparison be made two-sided?

**Yes on any fixed finite set of the thermal modes below.** An observer can test the same first derivative by varying a positive mixture on both sides of the reference. The construction uses supplied coherent preparations. Its allowed range shrinks to zero on including higher frequencies of this very beam.

[Source and detector](null_beam.md) · [Prediction](thermal_path.json) · [Calculation](thermal_path.py) · [Checks](test_thermal_path.py)

## 2a · One mode, three settings

Use the longitudinal gradient mode of the [beam](null_beam.md#one-yes-or-no-setting-on-three-ensembles) on the band [1/4,1]. The input receipt uses the five-write calibration of group 4077605815 and prepared guide signs. Its no-click rates are forecasts in the effective field. Assume ideal mode access, unit efficiency and calibrated displacement. From its three rates recover N=1/p₀−1 and L by [the finite attenuation identity](NullBeam.lean) at squared drive 4096. N is .10888360. Rotate the quadratures so the linear profile displaces the real component by √L per unit amplitude. The two quadratic profiles displace this mode oppositely.

On fresh copies C now draws a coherent amplitude with independent centred real and imaginary components of variances N/2+tL and N/2. Hide the draw. D tests whether the oscillator has zero quanta, retaining both answers. For |t|<N/(2L) the two variances are positive. At zero their mixture gives the thermal mode. These t values label covariance changes, distinct from the original nonnegative squared drive.

A coherent amplitude z gives zero with probability exp(−|z|²). Gaussian integration gives p(t)=p₀/√(1+2p₀tL). Thus p(t)⁻² is affine. Two readings predict the third. For the three local velocities along the beam axis the held values are

| v | t=−256 | t=0 | t=256 | symmetric radius |
|---:|---:|---:|---:|---:|
| 0 | .90555049 | .90180790 | .89811134 | 3047.38 |
| +.6 | .90274205 | .90180790 | .90087666 | 12152.40 |
| −.6 | .91758671 | .90180790 | .88681607 | 737.24 |

The smallest endpoint separation exceeds .00186. Simultaneous absolute errors below .00093 per endpoint preserve its sign. This is a resolution requirement. It excludes no systematic mismatch of the physical mode.

The mean occupation increases by tL. At the thermal reference the entropy derivative in nats is L log(1+1/N), **.44859654 times** the full regional slope for each velocity. The test also differentiates the Gaussian entropy using the symplectic eigenvalue √[(N+1/2+2tL)(N+1/2)]. Predicting the region from one mode uses the verified beam profile as an additional premise.

## Why every bounded reading has the same tangent

Take a finite family of oscillator modes in which the reference is a Gaussian mixture of coherent amplitudes with strictly positive real covariance Σ. This includes finite orthogonal positive frequency bins of the [clock strip](strip_limit.md#1--which-clock-comparisons-suffice) away from zero with positive thermal occupations. Include both real components of each amplitude. Let f,g,h be the projected displacement vectors of all three profiles and set

    D = ffᵀ + ggᵀ − hhᵀ.

The signed beam uses a fair choice of f or g scaled by √(2s) against h scaled by √s, each with a hidden common sign. Writing p for the Gaussian density, Taylor expansion of the translated densities at s=0 gives the difference of right derivatives as ½ Σᵢⱼ Dᵢⱼ ∂ᵢ∂ⱼp. The odd terms cancel. This is exactly the derivative of the centred Gaussian density with covariance Σ+tD. Both expansions hold in L¹ since Gaussian derivatives are integrable with uniform tail bounds near the reference. Integrating the unit-trace coherent projectors transfers the equality to trace norm, including joint measurements. On the single gradient mode g=−h leaves only the real variance change L.

Whitening gives the sharp open symmetric interval of strict positivity

    |t| < 1 / ‖Σ⁻¹ᐟ² D Σ⁻¹ᐟ²‖op,

unrestricted for D=0. At a finite endpoint at least one of the two signs gives a zero eigenvalue. The tests include a mixed two-mode example with both signs of eigenvalue.

## Why this does not yet prove stationarity

On the longitudinal band [j,j+1] for j≥1, normalize the same filter H=2π√x/sinh(πx). With R the flat radius and λ the temporal slope of the null coordinate, the [mode formulas](null_beam.md) give

    Nⱼ ≤ 1/(exp(2πj)−1),
    Lⱼ ≥ R⁴λ² 16π² j(1+j²) exp(−2π(j+1))/3.

Indeed H²≥16π²j exp(−2π(j+1)) throughout the unit band. Hence Nⱼ/(2Lⱼ) tends to zero. In the rest frame it drops from 573.76 for [1,2] to .401 for [16,17]. A positive joint covariance must have positive marginal variances. This rules out a uniform two-sided interval for this linear coherent covariance prescription. Other paths remain possible. The [full entropy limit](current_ball.md#two-independent-routes-to-the-derivative) uses a different argument with two right derivatives.

**2b · Geometry.** The [stationarity lemma](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53) requires an admitted two-sided path at fixed proper volume with a saturated generalized entropy ceiling. Two one-sided upper bounds cannot be subtracted to obtain equality. The [compact squeeze](coupling_choice.md) preserves the regional entropy on its unitary orbit. This mixed preparation changes it. Neither the mode settings nor the registered terminal signs supply the physical path, independent area calibration or ceiling on the whole region.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.thermal_path` and test `test_thermal_path.py` from the repository root.
