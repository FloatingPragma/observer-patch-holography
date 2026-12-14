# Recovering a volume change from two kinds of crossing

**A single rim clock and the directions of first exit can separate spatial contraction from a change in clock rates.** The proposed experiment uses two waves whose speeds respond differently to a change of wavelength. The shape calculation cancels both unknown refractions. It needs no calibrated interior clocks, absolute rest energy or gravitational constant.

The [six v4 observers](../row_27/dispersion_survey.md) can read the local wave coefficients. The paths below are synthetic checks of the inference. No observed path across a reconstructed ball has yet supplied these times or bearings.

[Calculation](speed_area.py) · [Inputs and predictions](speed_area.json) · [Algebra checks](test_speed_area.py) · [Lean elimination and error bound](SpeedArea.lean) · [Direct trajectories](test_speed_rays.py) · [Carrier control](test_speed_carrier.py) · [An alternative using pitch intervals](rim_action.md)

## 2a · The comparison to make

Use the [six-holder Level 4 follow-up](six_radii.md) on 288–291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Compare the inner, middle and even inner arms to the uniform reference with the same exterior. For each radius identify the rim independently. A station such as 291 could serve as launcher only after verifying that it is on the chosen rim. A second set of observers must identify first exits around that rim. The path index alone does not place these observers.

* Fix the pitch at emission using a common local standard. Draw launch sine a relative to the inward normal. Follow an identified narrow packet to its first rim crossing. Reverse it immediately along the same path. On the launcher's own clock let T be half the round trip after correcting for service delays. Allow no unrecorded paths, filtering of misses or speed-dependent waiting.
* Compare the two rim directions in one plane about the same surveyed centre. Record the swept angle Φ in radians, including winding. This requires directions of actual crossings, not the analyser setting or the change of an internal colour. Calibrate this comparison independently of the entropy instrument.
* Form M and J at each pitch. These are averages with normalized sampling densities. Equivalent fresh trials can be used for the two averages. Take their fractional slopes t = δ log M and j = δ log J about the same flat, constant-rate reference, per unit mixture parameter.

    M = ∫₀¹ 2a T(a) da,          J = ∫₀¹ 3a² Φ(a) da.

The first two envelope pitches are π/3 and 2π/3. Reserve π/2 for a prediction. Local v4 release comparisons give d = d log v / d log k equal to −.172743, −1.451039 and −.523599 respectively on the selected branch. Here v is the derivative of the measured frequency law. Interpreting k and v as local radial momentum magnitude and group speed in an isotropic medium is an explicit hypothesis.

## 2b · Removing the clock profile

Assume a regular, static spherical geometry with proper radial increment g dr, area radius r, rim R and lapse N normalized to one at the rim. Require transparent reversible rays with local isotropic dispersion, velocity parallel to the wave vector, no mode changes, and conserved angular momentum. Let k(r) be the local magnitude, k₀ its rim value and y = r k(r)/(R k₀). Require increasing y from 0 to 1 and one regular turn at y=a. The local sine is a/y. Following the inward and outward halves gives

    T = 2∫ g y dr / (Nv √(y²−a²)),       Φ = 2∫ g a dr / (r √(y²−a²)).

Interchange the positive integrals. At fixed y the integrals of a and a³ over √(y²−a²) from 0 to y are y and 2y³/3. Thus the [light chord identities](chord_survey.md) extend to

    M = 4∫₀ᴿ g y² dr/(Nv),          J = 4∫₀ᴿ g y³ dr/r.

At reference g=N=1, M=4R/(3v) and J=4/3. Write x=r/R, use averages ⟨f⟩=3∫₀¹ x² f dx and take derivatives at fixed x. Put

    V = 4π∫₀ᴿ r²g dr,        B = δ log(V/R³) = ⟨δg⟩,
    h = δ log R,             n = ⟨δ log N⟩,         qᵢ = −⟨δ log kᵢ⟩.

With the rim pitch fixed and the same local speed law throughout, δ log vᵢ = dᵢ δ log kᵢ. The measured slopes must obey

    jᵢ = B − 3qᵢ,            tᵢ = B + h − n + (dᵢ−2)qᵢ.

A common fractional timing drift can also enter the intercept. It drops out of the first inference, though it would bias a radius estimate. Subtract the two equations for 3tᵢ+(dᵢ−2)jᵢ. The [finite proof](SpeedArea.lean) checks elimination and uniqueness given these equations.

    B = [3(t₁−t₂) + (d₁−2)j₁ − (d₂−2)j₂] / (d₁−d₂)
      ≈ −1.699717 j₁ + 2.346873 t₁ + 2.699717 j₂ − 2.346873 t₂.

**This step permits unrelated q₁ and q₂.** If d₁=d₂ the two refractions can absorb any change of B by changing the common intercept. Light alone with a frequency-independent speed has this degeneracy. Two arbitrary velocities also fail if their logarithmic derivatives coincide.

For exact d and absolute errors ε in each time slope and δ in each bearing slope the error is at most

    [6ε + (|d₁−2|+|d₂−2|)δ] / |d₁−d₂|.

The sum of absolute gains is below 9.094. If using estimated slopes d̂ᵢ, include Σ |d̂ᵢ−dᵢ| |jᵢ−B| in the numerator, use d̂ in the other coefficients and divide by the measured gap. This follows by subtracting the two linear identities. Bound the extra distances independently or move the error in B to the left if the gap permits. A relative time-slope bias of .01 on the first channel alone shifts B by .02347. An intrinsic change of material dispersion, a reflection delay or direction-dependent trapping can imitate a spatial effect.

### Consequence for the gravity comparison

At the flat reference a small rim motion cancels from B. Since A=4πR²,

    δ log A − (2/3)δ log V = −(2/3)B.

Use matched proper volumes or independently correct the moving boundary in the entropy record. For the [regional readings](angular_area.md) with entropy slope S′ in nats, fixed-volume stationarity requires η A B = 3 S′/2. The first radius gives the following predictions.

| Source | S′ / ln 2 | Required η A B / ln 2 |
|---|---:|---:|
| Inner | 1/1600 | 3/3200 |
| Middle | 1/3200 | 3/6400 |
| Even inner | −1/1600 | −3/3200 |

The unknown scale cancels in the signed ratios **2, 1, −2** for B. At the next two radii the inner to middle ratios become 15/11 and 35/31. The calculation reads the existing entropy receipt only for these targets. No entropy reading enters the reconstruction weights. Passing such a comparison would test the proposed fixed-volume relation. It would still require independent stress, area calibration and the remaining [regional theorem inputs](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1179).

## Recovering the lapse and checking the volume

A stronger hypothesis makes two further predictions. Suppose the same static time translation gives the ray energy N(r)[ω(k(r))+b] + U(r), with a common constant b and a possible additive potential whose first variation is independent of pitch. U is constant on the reference. Constancy along each ray gives

    kᵢ vᵢ qᵢ = ωᵢ n + z,         z = b n + ⟨δU − δU(rim)⟩.

From qᵢ=(B−jᵢ)/3 the difference gives n when the frequencies differ. Either time reading now gives h, provided the rim clock is calibrated. Check **δ log V = B+3h** directly. This determines a volume change without fixing b. Three bearing slopes alone can recover B,n,z on the stated pitches, even with no timing data. The sum of absolute gains for B grows to 20.463 or less. This last route cannot check that the volume stayed fixed.

If the potential contribution is independently zero and n is resolved away from zero, z/n would identify the common energy offset in these wave units. A spatially varying additive potential produces exactly the same first-order signal as a change in b. No gravity-based mass follows from the calibration. The pure offset control in the receipt allows a nonzero potential contrast. A constant b alone cannot produce it at n=0.

Use the first two settings to predict j₃,t₃ on the reserved π/2 setting. The [coefficient table](speed_area.json) gives absolute gains below 1.438 and 1.739 before the errors in the held readings themselves. This tests a common refraction law. A fit of four numbers to four inputs alone has no such check.

### Controls that could fail

* **Direct integration.** The [trajectory calculation](test_speed_rays.py) uses x=r/R, R=exp(.17u), g=1+u x²(.5+.1x²) and N=exp(.2u(1−x²)(1+.3x²)). It follows 48 launch directions at 48 points for each half-ray and independently integrates the radial expressions at 31 nodes. At u=.25 both means agree to 2×10⁻¹² with either b=0 or .37. Centred derivatives around zero recover (B,h,n,z)=(12/35,.17,79/875,b·79/875) to 2×10⁻¹⁰. The third setting passes. Keeping the timing term alone gives .5437 or .5841 instead of .3429.
* **Momentum origin.** Measuring a cell phase permits lifts differing by 2π. The envelope convention itself needs justification. On the [fixed-volume synthetic arm](test_speed_carrier.py), taking π+k as the momentum instead of k fits the first two settings but returns B=.06217 instead of .12. It misses the held bearing and time slopes by .00432 and .00304, both outside a .001 absolute error per slope around the nominal readings with exact calibration. Use .0005 per slope if both the initial readings and the rival comparison can vary within the budget. At zero lapse and offset variation this control loses its power.
* **Source and apparatus.** On the actual [six-holder comparison](../row_27/dispersion_survey.md), the known launch differences cancel the common preparation by design. Changing the contacts affects even the signed wave. A successful geometry comparison must follow a localized signal, establish the radial and transverse ray assumptions and retain the underlying detector records. None of the synthetic traversals is a recorded Level 202 or Level 4 flight.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.speed_area"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_speed_area" "$m.test_speed_rays" "$m.test_speed_carrier"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SpeedArea.lean)
~~~
