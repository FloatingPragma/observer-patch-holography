# Four frequencies separate radius, clock rate and a potential shift

**At a positive radius, three angular phase differences determine one radius, one relative clock rate and one frequency shift, if a solution exists on the calibrated branch.** Measuring the corresponding radial phases would then give proper volume without first deciding which recorded ticks make one second. This provides an independent test of the proposed entropy and area balance.

The six-holder experiment supplies a local wave calibration. The transverse and radial paths used below are **synthetic controls**. No v4 observer has yet recorded the required phase comparison on a surveyed sphere.

[Local calibration and controls](phase_volume.json) · [Reconstruction](phase_volume.py) · [Bracketing the solution](phase_bracket.md) · [Four-sample implication in Lean](PhaseVolume.lean) · [Finite checks](test_phase_finite.py) · [Precision at two shells](phase_precision.md) · [Independent slope calculation](test_phase_volume.py)

## 2a · Calibration and new measurements needed

Use prepared follow-ups on 288–291–290–481–483–480, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior and active contacts. Each sweep is two continuing records including waits. On copies of the dephased, middle, inner and even inner comparisons at the common uniform reference, measure [spatial phase and two-count return](../row_27/dispersion_survey.md) with the opposite wave injections at cell pitches π times 1/8, 1/4, 1/2, 2/3. Reserve π/3 as a fifth test. Check the [signed current](../row_27/cell_current.md) with fixed inputs. The receipt contains local probabilities, slopes of the frequency law from the current, and synthetic surveys in separate fields.

The measured branch agrees with cos ω=(1+cos k)/2. Its inverse and derivative are

    k=ψ(ω)=acos(2 cos ω−1),      ψ′(ω)=√(1+1/cos ω)=1/v,     0<ω<π/2.

The common local guide calibration is in cells and sweeps. The spatial phase convention may contain a constant momentum offset. Injection is coherent and extends over the three cells. Changing the source cancels in the difference of the injected signals by linearity. This gives a dispersion calibration, with no evidence yet of refraction by the material.

For a new experiment, suppose the observers identify a common static spherical region with line element

    −N(r)² dt² + g(r)² dr² + r² dΩ².

Here t is the time translation reconstructed from stationary comparisons. Only ratios of N enter. Let R be the outer rim. Use the same monotone dispersion in **local proper** units, isotropic and reversible, with conserved frequency N(ω(k)+b)+U. The offsets b and the spatially varying U are unknown. Use a common law on all frequencies, without extra mode conversion or a change in the local pitch or clock units between arms. Calibrate the phase separately from any material analyzer and service delay, including stationary endpoint phases. This model of propagation is an assumption to test.

At the rim launch four distinct increasing frequencies w₀,…,w₃ on the stated branch. On every shell identify the same four stationary signals. Require a physical angular path and radial path on the same static geometry, with measured directions. Compare **unwrapped** propagation phases. For example one could use two directions around a great circle with all guide and turning phases independently removed, and a reflected radial signal with its return phase halved. Verify that the guided signals have the local dispersion of the free signals. An uncompensated beat includes a temporal phase −Δω Δt. At each station refer each returned signal to its own local oscillator and its recorded launch, and subtract the calibrated turnaround and service phase before differencing. Test reciprocal timing on copies. Record missing or ambiguous returns. Retain the same frequency ordering on both paths.

* Let hᵢ be the difference of consecutive tangential phases per radian at the shell. A full circuit divides the phase difference by 2π.
* Let zᵢ accumulate the corresponding radial phase difference from the centre to the shell. Compare the increments on successive shells.
* Predict the phase between the second launch and the fifth test at each shell. Predict radial increments in the other two bands using the first. Failure of a held comparison, unresolved winding or different inferred proper increments bars this calibration.

An internal colour rotation is not a direction of travel. The [two-time colour responses](response_action.md) have a fixed frequency support across these source changes. No line in that comparison has yet been identified as a radial or angular mode of a shared region.

## 2b · A finite inverse

Write a=N(R)/N(r), s=(a−1)b+(U(R)−U(r))/N(r) and let Δ take consecutive differences. Conservation along the path gives local frequencies aw+s. A pitch offset constant across frequencies cancels in

    qᵢ = Δψ(aw+s)ᵢ,       hᵢ=r qᵢ,       dzᵢ=qᵢ g(r)dr.

Solve the three equations for h at each shell with r,a>0 and every local frequency in the open band. The solution gives area 4πr², relative lapse 1/a and the combination s. It cannot split b from the varying potential. At the centre r=0 the angular readings alone are uninformative. Obtain the centre limit from regularity or bound the unsurveyed core separately. If the sweep and pitch calibrations relate to proper units only up to a common factor, dimensionless shape and lapse ratios survive. Absolute volumes require the ruler.

**Uniqueness.** Two solutions would give four zeros of ψ(Ax+B)−Cψ(x)−D for x=aw+s, with A,C positive. All intermediate values stay in the band. By Rolle's theorem, Aψ′(Ax+B)/ψ′(x)=C at three distinct points. Taking the derivative of the logarithm between them gives two zeros of F(Ax+B)−AF(x), where

    F(x) = 1/(log ψ′)′ = 2 cos x cot(x/2),
    F′(x) = −2(1+cos x) − 2 cos x/(1−cos x).

F is positive and strictly decreasing, with strictly increasing derivative. A further application of Rolle between those zeros gives Ac+B=c. At the right zero v, the sign of Av+B−v equals that of A−1 since v>c. Yet F(Av+B)=AF(v) requires the opposite sign unless A=1. Thus A=1, B=0 and the first two distinct values give C=1, D=0. [Lean](PhaseVolume.lean) verifies this implication given the derivative and monotonicity hypotheses. It assumes no Einstein equation or specific volume. Existence, phase identification and the trigonometric calibration are separate.

The Jacobian also has full rank. A null variation would make D+Cψ(x)+(Ax+B)ψ′(x) zero at all four points. Its derivative divided by ψ′ has three zeros, putting (C+A)F(x)+Ax+B at zero three times. Strict convexity of F forces C+A=0, then A=B=C=D=0. With only three frequencies, the [alternative calibration](test_phase_finite.py) preserves the first two h values while changing the radius by more than .005 and missing the third h by more than .001. Thus four settings are minimal for smooth local inversion from these differences alone with an unknown shift and clock ratio.

**Volume.** Use dℓ=dz₁/q₁ and

    V = 4π ∫ r² dℓ = 4π ∫ r³ dz₁/h₁,        B = 3V/(4πR³).
    Area / area of a flat ball at the same volume = B^(−2/3).

Here B denotes the dimensionless shape itself. Its first log variation is the B of [the nested survey](../row_27/nested_rays.md). For sampled stations an enclosure of r²/q₁ on each interval times the measured positive increment of z₁ bounds its contribution. Point samples alone do not establish such an enclosure. The computed integrals use 24 quadrature nodes in specified smooth controls. They are checks of the inverse, with the sampling supplied. They give no interpolation bound on an unsurveyed interval. The [local precision test](phase_precision.md) bounds radius error by .00090 at two specified shells for the stated frequency and phase tolerances. Conditioning can deteriorate when frequencies approach one another.

## Controls

Use x=r/R, g=1+Gx², N=exp[f(1−x²)], U=u(1−x⁴) and b=.37. The reconstruction receives the phases, without the interior node coordinates or profile parameters. Here B=1+3G/5. The uncorrected estimate for one band is J=3∫h² dz/h(R)³.

| Synthetic case (R,G,f,u) | Three uncorrected J values | Recovered B |
|---|---|---:|
| (1,0,0,0) | 1, 1, 1 | 1 |
| (1,0,.12,0) | .860, .830, .740 | 1 |
| (1.05,.25,.09,−.035) | 1.036, 1.018, .955 | 1.15 |
| (1.15^(−1/3),.25,−.035,.012) | 1.200, 1.210, 1.255 | 1.15 |

The last case has the same volume as the first and area ratio .911034. This ratio was set by the synthetic geometry. It is not a detected contraction on v4. The fifth angular comparison and remaining radial bands agree within 10⁻¹⁰. A supplied shift of .015 only in the fifth comparison fails. The [separate first-order check](test_phase_volume.py) uses different profiles and differentiates J. Its three log slopes recover the shape, mean lapse and potential combination with the same matrix as the [three-interval calculation](rim_action.md), replacing the volume slope there by the shape slope.

**Why one band fails.** In units h=z with 0≤z≤1 choose any positive q and set r=z/q, dℓ=dz/q. For q=exp[λz²(1−z²)], |λ|<1/2, r increases, the centre is regular and both end calibrations stay fixed. All these choices give the same radial and angular phase readings at that band while B=3∫z²/q³ dz has derivative −18/35 at zero. This also explains the need to test the common isotropic dispersion and physical units.

## What a fifth frequency misses

If an unknown local multiplier c changes the spatial momentum in both directions, substituting c qᵢ for qᵢ, r/c for r and dℓ/c for dℓ preserves **every** angular and radial phase difference. The volume element changes by c⁻³. A smooth change confined to the interior keeps the rim ruler fixed. In a survey the radial increment is an integral along a path. The synthetic controls use its local integrand with quadrature weights.

An [independently timed round trip](../row_27/phase_range.md) resolves this spatial ambiguity under a common proper clock calibration and isotropy. The same dispersive wave's group delay does not supply that independent reading. If the clock conversion can vary as well, even the independent echo leaves a joint rescaling of times and lengths unresolved.

## What this would prove

On the [two-count source preparations](short_echo.md), fix the centre, shared region, local standards and ordinary area calibration independently. Match proper volumes or justify a first-order subtraction at flat reference. If κ is the independently determined strength and Dⱼ the measured regional coefficients, fixed-volume stationarity predicts δ log Bⱼ=3κDⱼ/j³. The middle and inner changes have equal total score and different D. At the first radius the inner change predicts twice the middle one. This is a comparison that can fail without choosing κ from the target. The same inferred lapse and radial lengths must also predict [unseen optical comparisons](../row_27/optical_spacing.md). These tests concern the geometric premise. Independently conserved action stress and the ordinary value of the coupling still have to be identified on the same construction.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.phase_volume"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase_bracket" "$m.test_phase_finite" "$m.test_phase_precision" "$m.test_phase_volume"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/PhaseVolume.lean)
~~~
