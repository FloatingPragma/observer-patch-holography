# Can the same records rule out the reversed bend?

**One signed comparison rules out the earlier reversal with the same surroundings. A different reversal survives all three comparisons.** This tests whether the [directional contact readings](../row_26/stress_balance.md) could supply the radial null sign needed by [the clock prediction](clock_closure.md). The new information is a weighted average. The sign along the entire ray remains open.

[Calculation](clock_null.py) · [Measured combinations and synthetic controls](clock_null.json) · [Independent checks](test_clock_null.py)

## 2a · Cancel the interior on the five-holder readout

Use the same Level 4 follow-up on 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Replay the [existing nine-channel frequencies](../row_26/regional.json) on fresh launches at the A origin. Use the registered exposure and waits unchanged. Mix uniform into reference with the label forgotten. Compare the matched redistribution separately. Take derivatives at zero admixture.

For each R = 1,2,3 use the [ticket weights](../row_26/stress_balance.py) at v = 0 and ±3/5. Let H(v) be the conditional entropy slope with all skips kept. Form

    U_R = R (600/190) H(0),
    V_R = R (600/190) (16/9) [(H(+) + H(−))/2 − H(0)].

The budget ratio puts the comparison on the original 190-ticket scale. In the path contraction, averaging removes the flux and subtracting rest leaves (9/16)(E+S) for energy E and longitudinal pressure S. Thus V reads the symmetric null combination in the **path** convention. The settings are analyser choices. No moving observer was inferred.

Take 5V₁−8V₂+3V₃. The three spatial ticket profiles with these radius factors combine to (90,0,0,0,90). On the stationary preparations the end pressures at this origin are 0 and twice the outer odd frequency p. Each end has energy 2p. Hence just the outer repeat predicts this comparison as 540s δp/190, with s = .55007253 from the reference. The full directional calculation gives **+.13103533** for uniform and **−.02146653** for matched. At fixed calibrated s, absolute repeat errors of 10⁻⁶ on each input cost less than .000013 on this prediction. The two calculations reuse local information.

## 2b · What the comparison would test

Grant the [clock and shell hypotheses](clock_closure.md) except the radial null sign. Also test the additional assignment that the **same** spatial kernel weights the static density and radial pressure responses on one slice, with the same conversion and no omitted walls, transverse mixing or other stresses. A moving ball need not implement this prescription. Neither the ticket rule nor the [action calibration](../row_26/stress_scale.md) proves it.

Use the notation there, dividing h, m and n by κ for the uniform direction. Write ρ=m′/x² and P=n′/x−m/x³ for the linearized rest and radial Einstein components in common units. Then x(ρ+P)=(n+h)′. In units of 8πηL²κ the proposed U and V become the following moments of ρ and ρ+P respectively,

    D_R[g] = ½ ∫₀ᴿ (R²−x²)x² g(x) dx.

The required rest moments are (18,180,570), the pressure moments (6,60,210). The combination above cancels everything below x=1. Its remaining kernel multiplying x²/2 is 5(x²−1) on [1,2] and 3(9−x²) on [2,3]. The required null moment is +540. A negative measurement on a variation, as for matched, is incompatible with an everywhere nonnegative **change** in that contraction under this map.

## Two discriminating controls

Use the same increasing mass and the two original lapse profiles on [1,2]. For a common completion outside that interval the script continues the mass to match the third rest moment. It chooses three lapse coefficients outside the interval to satisfy the pressure moments on the baseline. This constructed calibration uses no bearing. It tests sufficiency of the proposed data.

Put u=2x−3 and W=(1−u²)³ inside [1,2], zero elsewhere. Both added profiles vanish with two derivatives at the endpoints. All three versions give zero endpoint clock slope and the same radial echo slope 68.19290. The table gives derivatives in the normalized units.

| Added n | Annular null | Bend slope | Clock slope at x=1.25 |
|---|---:|---:|---:|
| 0 | 540 | +18.09749 | 0 |
| 2000uW | −602.85714 | −5.57800 | −421.875 |
| 160000u(u²−3/11)W | 540 | −4.96675 | +767.045 |

By parts the pressure change from an added lapse profile is −½∫(R²−3x²) δn dx. The original reversal changes each of the last two pressure moments by 1600/7. The new one changes none, since ∫u⁴W/∫u²W = 3/11. **Even granting all three exact stress moments, the sign of the bend does not follow.** A calibrated interval comparison at 1.25 would distinguish these examples. The five holders supply no such station.

More generally any gap between finitely sampled clock radii inside (1,2) admits a smooth bump g supported in that gap. Add its third derivative to n. All three pressure moments and all sampled radial echo slopes survive by integration by parts. The angular kernel x/[2(x²−1/4)³ᐟ²] has strictly negative third derivative, so the bend changes for any nonzero nonnegative g. Either sign is possible by scaling the tangent and taking sufficiently small changes. A regularity bound, a directional balance on smaller regions or a measured angularly weighted clock integral could exclude these alternatives. No such control or observed gravitational propagation follows from this path alone.

## One sufficient replacement for the pointwise null sign

Put w(x)=1/√(x²−1/4). Substitute n(x)=h(1)−h(x)+∫₁ˣ y(ρ+P) dy into the sweep formula and exchange the integrals. The exact addition to the first lower expression in [the bearing calculation](clock_closure.md#2b--a-lower-bound-without-a-vacuum-exterior) is

    J = ½ ∫₁² x [w(x)−w(2)] (ρ+P) dx.

Thus **J ≥ 0 alone** suffices in place of the pointwise sign, retaining the mass assumption. The lower bound for the sweep becomes 7.2375 + J in the normalized units. The two alternatives with null moment 540 differ in J by more than 23. This weight would require an independent radial comparison. The three nested tickets do not supply it. A [weighted clock and ruler survey](clock_survey.md) gives a finite comparison under explicit resolution and smoothness bounds.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.clock_null"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_clock_null"
~~~
