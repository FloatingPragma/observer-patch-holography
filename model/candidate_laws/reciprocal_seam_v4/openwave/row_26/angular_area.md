# What would identify area, stress and the coupling?

**Compare two preparations with the same total score, sweep-mean longitudinal pressure and mean sweep phase.** At the smallest trial radius, the inner one requires twice the geometric response of the middle one. This test eliminates the unknown coupling. The underlying colour comparisons are available. The transverse distances and proper radial intervals are still missing.

[Source records](six_radii.md) · [Calculation](angular_area.py) · [Predictions](angular_area.json) · [Controls](test_angular_area.py) · [Shell algebra](AngularArea.lean) · [Stress bound](SixScale.lean) · [Report distinguishability](ReportCapacity.lean)

## 2a · Hold the preparation and reference fixed across instruments

Use the [same simulated Level 4 follow-up](six_radii.md#three-regional-responses), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number the equal-charge holders 288–291–290–481–483–480 from 0. Keep the balanced exterior. A serves 12 and 34, B serves 01, 23 and 45. Count each local continuing record including waits. Use aligned releases and fresh, equivalent trials for incompatible measurements. The [timing probe](../row_27/pulse_balance.md) can change a local reading while preserving the total.

At I/729 vary by t times the difference between a chosen marker preparation and the dephased one, with no launch label. Use |t| ≤ 1/128. All these perturbations have operator norm at most 1/6 before multiplying by t. Write primes for slopes at zero. The local four-basis comparisons give score changes qᵢ′. Observer 288 can test the preparation class with three remote contrasts and a fourth held out. Separately the specified 2400-setting register gives entropy in nats. With trial coordinates xᵢ=i−5/2 and radii j=1,2,3,

    Dⱼ = 6 Σᵢ (j²−xᵢ²)₊ qᵢ′,          Hⱼ′ = ln(2) Dⱼ/(2400j).

| Preparation | Total Q′ | Sum of sweep-mean pressure changes | D₁ | D₂ | D₃ |
|---|---:|---:|---:|---:|---:|
| Inner | 1/3 | 0 | 3/2 | 15/2 | 35/2 |
| Middle | 1/3 | 0 | 3/4 | 11/2 | 31/2 |
| Outer | 5/6 | 1/2 | 3/4 | 29/4 | 111/4 |
| Even inner | −1/3 | 0 | −3/2 | −15/2 | −35/2 |
| Dephased | 0 | 0 | 0 | 0 | 0 |

The pressure average matters. At the A and B origins the inner changes sum to +1/3 and −1/3 respectively. Middle gives −1/3 and +1/3. Use a complete sweep on both arms. If the geometric instrument samples one origin only, alternating stress is a confound. The code checks the three moments against the recorded entropy slopes and recomputes the site and pressure changes. The three weights distinguish where a change occurred. Assigning them to **proper balls** is a separate hypothesis.

## 2b · An independent area comparison

Suppose the observers' surveys on a common rest slice support a regular spherical metric dℓ²+r(ℓ)²dΩ² with increasing area radius r. The diameter assignment places 290 and 481 at ±L/2, 291 and 483 at ±3L/2, and 288 and 480 at ±5L/2 in the flat reference. Verify this assignment, the centre, and agreement in transverse directions. The path labels alone supply none of them.

1. At two neighbouring shells compare two fixed bearings separated by angle θ. Additional transverse reporters must measure intrinsic shell arcs s₊ and s₋. They give r=s/θ. A shortest path through the interior can give a different length.
2. Independently measure proper radial separation Δℓ using calibrated rods or signals. Then θ Δℓ/(s₊−s₋) reads the mean radial gain g=dℓ/dr over that interval. Require a resolved positive denominator. With |g″| bounded, the midpoint error is at most sup|g″| Δr²/24. In a static optical coordinate a with dℓ=N da, delay-corrected round trips τ₊,τ₋ timed by opposite endpoints give Δℓ≈(τ₊+τ₋)/4 with trapezoid error at most sup|N″| Δa³/12. This requires proper clock calibration and null propagation.
3. At rim radius R average the gain at r=R Z^(1/3), with Z uniform on [0,1]. The averaging weights come from measured radius ratios. No entropy score enters. If a [crossing survey](chord_survey.md) is also available, it must agree.

Writing u for the proper-volume average of dr/dℓ, this gives the exact identities

    B = E[g] = 3V/(4πR³) = 1/u = 3JW/(4M)   (last equality on the optical hypotheses),
    A = 4πR²,       A³ = 36πV²u²,       A/A_flat(V) = B^(−2/3).

Indeed V=4π∫r²dℓ, and ∫r²dr=R³/3. [Lean](AngularArea.lean) sums the shell identities and checks the scalar consequences given the derivative identity. At a flat reference B=1 at every radius. Hence any smooth motion of the rim cancels from the first variation of B. The fixed-volume area slope a obeys

    a/A = (log A)′ − (2/3)(log V)′ = −(2/3)B′.

This only removes first-order motion about flat space. The entropy comparison still needs the matched proper region or a justified subtraction of the moving-reference term. Away from flatness, match volumes explicitly.

### Why even perfect radial clocks leave all three responses free

Take a static metric of unit lapse. Set x=ℓ/L and on a neighbourhood of 0≤x≤3 consider

    r(ℓ,t) = ℓ [1 + t Σₖ aₖ x^(2k)],       k = 1,2,3.

Here t labels the preparation. For sufficiently small |t| this is smooth, regular and increasing. All lengths and light travel times on the prescribed radial paths agree exactly with flat space, including round trips on each clock. No shortest-path claim is needed. No angular intensity, focusing or nonradial data are included. At a rim of fixed proper radius jL the derivative of log V is Σₖ 6aₖ j^(2k)/(2k+3), by integrating 4πr². Subtract three times the fractional change of the rim radius to get

    Bⱼ′ = Σₖ cₖ j^(2k),         cₖ = −3(2k+1)aₖ/(2k+3).

The map to the three slopes is invertible. Divide by j² and interpolate a quadratic at 1,4,9. [Finite proof](RadialBlind.lean). Consequently **any three target slopes**, including the gravity prediction or three zeros, fit the same radial timing data. These are competing geometric descriptions before imposing field equations or a boundary dictionary. They make no claim to be independent solutions of v4 or Einstein dynamics.

As a numerical control use κ=.001 and the inner prediction. The [receipt](angular_area.json) gives exact coefficients with |dr/dℓ−1| ≤ .792|t| through 3L. At the proposed station of 291, keep ℓ=3L/2 fixed. Compare the shell arc to an additional reporter at known angular separation θ. The signed difference in s/(θℓ) between t=1/128 and −1/128 is about −.000061485. It vanishes in the flat control. Absolute error .00001 per arm, including bearing and placement, suffices to separate these two predictions. The signal size here uses a synthetic κ. No such transverse record is supplied by the six-holder comparison. Three arc slopes at ℓ/L=1/2,3/2,5/2 recover the polynomial uniquely **within this family**. Outside that family use the bounds below.

### What the existing v4 instruments can read

[Observer 482](chord_spokes.md) times the part of a response that needs both remote stations. Two stations with the same direct return can give different joint returns with a third. [Observer 346](../row_27/chord_loop.md) checks the angular interpretation on a separate Level 3 chart. The [triangle bounds](chord_bounds.md) specify how calibrated optical travel, bearings and clock rates could constrain an area radius. The [four-emitter comparison](../row_27/sky_shape.md) tests an independent distortion. No one of these measurements currently supplies a transverse ruler on the six-holder material. The [field reader](../rest_reference/field_blind.md) misses the guide bridges, and [direct colour strength](../row_27/six_beams.md) fails an optical consistency check. The field and material experiments use separate preparations.

### How much interior information?

For monotone shells of proper thickness hᵢ bracket 3V/(4π) between 3Σ hᵢ rᵢ² and 3Σ hᵢ rᵢ₊₁². The code propagates independent radius and thickness intervals. If extra smoothness is established, put x=(r/R)² and F(x)=∂ₜg at fixed x. At a regular centre F(0)=0. **One interior gain slope** at r/R=√(5/7) gives

    |B′−(21/25)F(5/7)| ≤ (2/441) sup|F‴|.

Integrate the quadratic interpolant at zero and the double node 5/7 against (3/2)√x dx. Its derivative coefficient vanishes after integration. The pointwise remainder is bounded by x(x−5/7)² sup|F‴|/6. A cubic saturates the error bound. For symmetric ±t measurements with absolute gain error ε per arm add ε/|t| plus t² sup|∂ₜ³g|/6 to the sampled slope uncertainty before weighting. Without independent smoothness bounds use the shell brackets.

**A control that defeats an exterior survey.** In units L=1 compare g₀=1+r² with g₁=g₀+d[−r³(1−r²)⁴/11]/dr inside r=1, identical beyond. Both are positive. Every exterior radius has the same radial distance even from the centre, yet ΔV/(4π)=256/165165 there. At r=1/2 the distance changes by −81/22528, resolvable against a null difference with .0008 absolute error per arm, including alignment and placement. These are mathematical controls. Neither geometry was observed on the guide.

## Which stress must the action produce?

Work in c=ℏ=1. A [single variation of the action](patch_action.md) gives the six local scores, a continuity law and a conserved sum. It leaves open which variation of an observer's proper time or separation implements those settings. To test that identification use work under a measured clock change at fixed rods and momentum transfer under a measured change of separation. Include supports, walls, exterior and transverse stresses or bound their variation. Compare on fresh copies with the [material action convention and G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

If each cell contributes integrated energy αqᵢ′ at |xᵢ|L and the flat conformal ball weight applies exactly, its predicted modular response is πLα Σ (j²−xᵢ²)₊ qᵢ′/j. Agreement with any nonzero D requires

    Lα = ln(2)/(400π) ≈ .000551589.

This is a test for the independent material measurement. With an absolute residual budget ε in the entropy slope, allow 6jε/(π|Dⱼ|) on Lα, plus coordinate and score errors. The normalization depends on which instrument supplies the bulk register. Adding deterministic skips at fixed work would change a per-trial slope.

### A proposed clock identification fails on these same arms

For a specific alternative let τ be proper duration per count, z=L/τ and C=ατ. Take symmetric longitudinal stress in units C, Cz, Cz² for energy, flux and pressure, as in the [five-holder test](stress_scale.md). Suppose the [mean integrated phase](stationary_action.md) per count equals the entire integrated energy minus pressure in these units. Writing o for the outer odd rate, the mean phase change per count is π(Q′−6o′)/8. Inner and outer both give π/24 per count per unit t. Therefore

    C/3 = π/24,        C(5/6 − z²/2) = π/24.

Positive z forces C=π/8 and z=1. The result for zC is **711.94 times** the kernel requirement. Holding zC at the required value, the [finite proof](SixScale.lean) bounds at least one absolute residual strictly above .0560996 radians per count per unit t for every z>0. The two signed residuals decrease with z. Their sum vanishes at the optimum, which solves 6(zC)z²+πz−14(zC)=0 with zC fixed. This excludes the joint identification just stated. A different physical variation or additional stress can change the prediction. No change to repair has been made.

## Fix the coupling once

An independent ordinary-material calibration of η in nats per proper area is required before an overlap intervention. One structural route is the [boundary capacity argument](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3831-L3855). Establish which records observers can distinguish on the same physical boundary. Prove additive surplus area for independent patches at fixed volume and monotonicity under lossless embeddings. Comparing powers of alphabets then [forces the logarithmic ratios](../../../reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/capacity/Sandwich.lean). For an independently measured binary surplus area a₂ this gives η=ln(2)/a₂ and G=1/(4η). One must also identify these costs with the actual area response for the same entropy convention. Inserting a Planck area defined through the target G cannot predict G independently.

**A report count is insufficient.** For a given first colour in the [time instrument](contact_words.md), write n,y for the masses of short no and yes. The three full masses are (n−y,y,y). Across the contact, retain both orientations with the same preparation. If yᵣ is the conditional yes mass for the other orientation, the forward full row is (n−yᵣ,y,yᵣ), using probabilities conditional on orientation throughout. Thus two inputs with identical setting-resolved short laws have identical full laws. No equiprobable hidden binary message at that fixed short law can be decoded above chance from the longer report. [Lean](ReportCapacity.lean) also bounds the full total variation distance by three times the short one. This leaves the entropy identity intact. With one fixed orientation alone, same and predecessor provide distinct full answers with the same short answer. The reversed setting separates them. The tested report alphabets do not establish the physical boundary dictionary.

### A held prediction before measuring a pull

Put κ=ln(2)/(2400·8πηL²). For a flat reference rim jL, the stationarity equation Hⱼ′+ηaⱼ=0 is equivalent to

    j³ Bⱼ′ = 3κ Dⱼ.

The [held test](AngularArea.lean) eliminates κ by cross multiplication against one nonzero reference. Thus **inner over middle must give 2, 15/11, 35/31**, respectively. The even arm reverses the response. Test the sign and magnitude as well as the ratios. For exact D the code intersects the positive κ intervals implied by independent geometric error bars. With uncertain D propagate its interval too, avoiding division across zero. The synthetic positive control passes, replacing middle by inner fails, and a finite-resolution null still admits small positive coupling. These tests do not determine the absolute strength.

With the common source, calibrated geometry, fixed-volume stationarity, conservation, directions and error controls in G1–G6, the finite regional implication applies to that domain. The [exterior prediction](six_radii.md#2b--what-gravity-would-predict) additionally uses support, pressure, regularity and transport assumptions. At radii 3L/2 and 5L/2 it predicts an inward acceleration slope ratio 25/9, a clock slope 16κ/15 and a bend slope about .937747κ. A direct microscopic pull need not be resolved once the complete implication has measured or proved inputs. The current experiment supplies neither a calibrated proper survey nor that complete implication on v4. OW-26 and OW-27 remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mod=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$mod.angular_area"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$mod.test_angular_area"
(cd Lean && for f in AngularArea SixScale ReportCapacity RadialBlind; do lake env lean -DwarningAsError=true "../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/$f.lean" || exit 1; done)
~~~
