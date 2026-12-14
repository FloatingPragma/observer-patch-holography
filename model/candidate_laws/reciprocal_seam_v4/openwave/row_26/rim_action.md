# A volume comparison without choosing a momentum origin

**Observers could test whether they held volume fixed by averaging the flight times and exit directions in three pitch ranges.** The mean uses the same clock on the rim. It needs neither an absolute rest energy nor a choice between the carrier phase and the envelope phase. A second comparison gives the radius. Together they would measure the change in boundary area at fixed volume.

[Computed coefficients](rim_action.json) · [Inversion](rim_action.py) · [Controls and precision](test_rim_action.py) · [Direct synthetic flights](test_rim_action_rays.py) · [Two-speed comparison](speed_area.md) · [Scalar identities in Lean](RimAction.lean) · [One local sender](../row_27/local_wave.md) · [Held clock and light predictions](../row_27/nested_rays.md)

## 2a · What has been measured

Use the [wave comparison](../row_27/dispersion_survey.md) and the [four local currents](../row_27/cell_current.md) on 288–291–290–481–483–480. These are simulated Level 4 follow-ups on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the same exterior. Add π/4 as the lowest endpoint. The receipt uses the spatial and temporal projections for k and ω, then the mean of the four signed currents from fixed inputs for v. The two-count sweep and two-holder cell are local units. Agreement with a derivative is a separate check.

| Cell pitch k | Frequency ω | Current per unit occupation v |
|---|---:|---:|
| π/4 | .548028 | .678598 |
| π/3 | .722734 | .654654 |
| π/2 | 1.047198 | .577350 |
| 2π/3 | 1.318116 | .447214 |

A proposed survey would use each interval between successive entries. In each interval draw k uniformly. Compare the two weighted means of flight time M and swept angle J from the [crossing experiment](speed_area.md#2a--the-comparison-to-make). Use identified first exits, matched preparations, the same clock calibration, known direction measure and fixed pitch at launch. Count every failure. These crossings have not been made on v4. On the three-cell wave the pitch is measured modulo a turn. Two possible smooth momentum assignments are k and k+π. The distinction changes the inferred response to refraction.

## 2b · A direct volume test

Assume the regular static spherical, reversible ray domain of the [two-speed calculation](speed_area.md), including its common time translation, isotropic local dispersion and optional additive potential. The Hamiltonian in rim clock units is N[ω(k)+b]+U. The local action along a ray has the canonical form ∫(p dx−H dt), with p the local momentum along the proper path and H the conserved rim energy. This geometric interpretation of the measured dispersion remains a hypothesis. Let p=k+α with unknown constant α on the band, v=dω/dk positive and d=p v′/v. Hold this calibration fixed across preparations. Primes on the band denote pitch derivatives. Use δ for a derivative with respect to preparation about a flat, constant-rate reference.

At each k, write t=δ log M and j=δ log J. Let L=δ log V be the sought volume change, n the mean lapse change relative to the rim and z the common energy offset term. The [first variation equations](speed_area.md#recovering-the-lapse-and-checking-the-volume) give, with q the mean fractional momentum decrease,

    3t − 2j = L − 3n + 3d q,        p v q = ω n + z.

Eliminate p. Since ω′=v, the result is a total derivative plus the volume term. For an interval [u,w] the observable Y is

    Y = mean(3t − 2j) = L − 3[(ω n + z)/v]ᵤʷ / (w−u).

The three means give three linear equations for L,n,z. No wave speed derivative is needed. A common additive frequency offset shifts z and leaves L unchanged. The matrix is invertible on the measured settings. In increasing interval order

    L ≈ −21.146781 Y₁ + 29.659453 Y₂ − 7.512673 Y₃.

The [receipt](rim_action.json) contains the full inverse. With exact endpoint calibrations the largest absolute gains for L,n,z are below 58.32, 23.23 and 31.71 respectively. Thus tiny systematic delays matter. If k,ω,v have respective absolute errors at most .0000014, .0000031 and .000021, the [componentwise check](test_rim_action.py) bounds the infinity norm of the inverse times the matrix perturbation by .097. With Y errors at most ε and nominal solution X, the maximum component error is bounded by (58.32ε + .097‖X‖∞)/.903. These are design tolerances. A change in clock or length scale between preparations requires its own calibration.

Average the log slopes at each pitch. Pooling the raw times before taking the log would weight the pitches by their different reference times. Absolute error s on each of t and j costs at most 5s on Y. A pitch-independent additive drift e in t shifts L by 3e and the inferred radius slope by e while leaving n and B=L−3h unchanged. A check of equal volume itself still needs that drift calibrated.

An [alternative grid](test_rim_grid.py) uses π times 1/8, 1/4, 1/2 and 2/3. The endpoint probes on the guide and the synthetic flights at both offsets pass. The gains on L,n,z fall to about 35.23, 13.46 and 17.72, with perturbation norm below .03846 for the same stated errors. The lowest frequency drops to about .277. Check that the full band still has positive local momentum and speed under the proposed lapse and potential shifts. No optimality is claimed.

## A radius from the action

One extra relation identifies the slope h=δ log R. At fixed preparation let Ω be the conserved energy, k₀ the selected rim pitch and p₀=k₀+α. At each radius r the fixed-energy condition gives ∂p(r)/∂Ω=1/(Nv). Differentiate the radial form of J with respect to Ω, keeping the geometry, calibration and potential fixed. Smoothness and positive group speed on the compact band allow this step.

    (R p₀)³ J = 4∫₀ᴿ r²g p(r)³ dr,
    ∂Ω[(R p₀)³ J] = 3(R p₀)² M,
    3v₀ M = R(3J + p₀ ∂ₖ₀J).

Consequently **even away from the flat reference** two intervals give two linear equations for R and Rα,

    3∫ᵤʷ v M dk = R(2∫ᵤʷ J dk + [kJ]ᵤʷ) + Rα[J]ᵤʷ.

The [finite proof](RimAction.lean) checks uniqueness and the volume cancellation given the scalar relations. The determinant must be resolved. At flat reference J=4/3 throughout, so α is invisible. The finite version requires the speed curve across the interval. Alternatively use slopes about the flat reference. Dividing the linearized relation by the reference gives 3(t−j)=3h+(k+α)j′. Integration removes the derivative,

    F = Y − [kj]ᵤʷ/(w−u) = 3h + α [j]ᵤʷ/(w−u).

Two different angular secants determine h and α. If both secants vanish the origin is unidentified but h=F/3. For equal nonzero secants the two are confounded. On the fixed-volume control the final two intervals have identical Y under the two momentum conventions. Their endpoint angles distinguish the conventions. This comparison assumes that the local ray law is fixed over each interval. With only two intervals and known h it can serve as a consistency test. A third interval supplies another check.

Now compare L with zero, measure the fractional area slope 2h and form the motion-corrected slope 2h−2L/3 at the flat reference. Compare it to the independent [entropy predictions](late_choice.md#2b--a-geometric-comparison-with-a-sign-and-a-scale) on matched regions. A nonzero n would make z/n a possible estimate of the additive wave energy only after excluding spatial potential shifts. This would still need a rest-frame and units calibration.

## Independent numerical controls

In the [curved test geometry](test_speed_rays.py), use radius exp(.17u), radial gain 1+u x²(.5+.1x²) and lapse exp(.2u(1−x²)(1+.3x²)) at x=r/R. Here u is a preparation parameter. The direct ray calculation uses no angular or temporal estimates derived from entropy.

* At u=.25, using 12 pitch nodes in each of the final two intervals gives R=1.043416056 and α=0 within 10⁻¹⁰ for b=0 and .37. Fitting a different radius with α=π on just the first interval misses the second integral by more than .038. The flat control cannot distinguish the origin.
* At u=0 the three-band derivative check uses eight pitch nodes per interval and 24×24 ray quadrature. The recovered (L,n,z) agree with (12/35+.51,79/875,b·79/875) within 2×10⁻⁹ for both offsets. The nonzero L includes rim motion. Omitting it would give the wrong volume.

These are numerical checks of the inversion on specified geometries. The ray interpretation, crossing records, physical clock standard and connection of the sampled boundary to the entropy instrument remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.rim_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_rim_action" "$m.test_rim_action_rays" "$m.test_rim_grid"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/RimAction.lean)
~~~
