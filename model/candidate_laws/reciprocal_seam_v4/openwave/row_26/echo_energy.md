# How much of a five-count reply could be travel?

**The proposed energy and area together leave too little time for the entire reply to be light travel.** In the changed preparation the round trip would take less than 3.414 of observer 12's counts. In the matched flat reference it would take less than 2.914. Both first replies register at count five. Even allowing for the one scheduled wait on the return leg leaves a discrepancy on the reference. A different delay can explain the timings.

This is a test of a proposed way to weigh a preparation. It gives no mass to a catalogue entry. In particular it does not infer zero gravity. The test uses a local source integral, which can differ from the exterior gravitational mass.

[Numbers](echo_energy.json) · [Calculation](echo_energy.py) · [Checks](test_echo_energy.py) · [Finite comparison in Lean](EchoEnergy.lean)

## Read the same three observers four ways

Use the Level 1 follow-ups on 0, 16 and 12, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Compare the reference and the uniform mixture on the same 26 channels. Keep all launches on independent copies, including blank launches and misses. These are computed probabilities on the prepared path. The error allowance of .0001 per frequency is a required resolution.

* Observer 16 [repeats its colour](finite_surplus.md#two-readings) with frequency r. The inferred relative duration action per continuing count is e = 2π(r★−r) = .1316583 on the changed preparation. There are two counts per sweep. Allow 4π times the frequency error, giving e > .1304016.
* Pool the two [long tag comparisons](prompt_balance.md) at their fixed ages. The normalized contrast C rises from .208954 to .240385. Hold the detector gain K fixed at the specified reference value. **Try** ηA = 2K/C with zero offset, true matched volumes and a flat reference ★. The resulting I = (C/C★)^(3/2) is the proper volume in units of 4πR³/3 for areal radius R. With ±.0003 on each C, ηA < .533524 and I < 1.238894. We allow the two upper errors independently. A gain error would require a separate allowance.
* On [two equal-phase sends](../row_27/tag_intervals.md), 0 sends 128 counts apart and 12 detects 128 counts apart. As in the [clock test](lapse_volume.md), try equal calibrated proper ticks, static equal-phase delays and one-bin arrivals. With 0 at the centre, 12 at the rim, their lapse ratio z is at most 129/128.
* In the [return experiment](../row_27/return_time.md), 12 sends at its own zero. A hit at 0 triggers an independently tagged reply. The response to both choices first appears at 12's count five, then five and seven when 0 waits one and two more visits. The count-five joint contrasts are .02969 and .03886 against zero at earlier stops. Interpreting this first statistical response as a physical arrival in (4,5] is an additional detector hypothesis. Equal bins alone do not measure equal durations.

The source hypothesis is **Eτ = e** in units c = ℏ = 1. Here τ is one proper tick of 12. E is the integrated proper energy above the flat blank, including any change in support, with the action measured by 16 converted to that same unit. This normalization, the blank subtraction and the absence of a hidden contribution are all being tested. Merely naming the tick in seconds cannot change the comparison.

## Eliminate the unknown radius

Take a regular static spherical region with increasing r, x = r/R, y = dr/dℓ > 0, U = 1/y and lapse 1 ≤ N ≤ z with N(0)=1 and N(1)=z. Use the [radial identities](../row_27/exterior.md#what-two-directions-give). Radial null convergence makes W = NU nondecreasing from one. Let u = R²G(n,n) for the static observer. Under the [directional calibration](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1198) with u = (2π/η)R²ρ, no background and no boundary layer omitted, E = ∫ρ dV. All integrals below run from 0 to 1 in x.

    J = π R E/(ηA) = ½∫ x² u U dx
      = ½∫(U + 1/U) dx − y(1).

The last equality integrates [x(1−y²)]′/(2y). The omitted endpoint at x=0 vanishes by regularity. This uses no pressure sign. An additive error b in u contributes at most sup|b| I/6 to J. In particular background curvature cannot simply be included in the subtracted energy.

Let B = ∫z U/N dx. Static radial null propagation takes RB/τ ticks at the rim. In the flat reference it takes R I^(1/3)/τ if the two rim tick units agree. Thus the **round trips without delays** are

    F = 2 ηA J B/(π e),      F★ = 2 ηA J I^(1/3)/(π e).

The time coordinate has cancelled. No pulse speed, propagation distance or absolute time zero is taken from the scheduler.

## Two bounds

First, ∫U ≤ ∫W ≤ ∫3x² W ≤ zI. The middle inequality follows by integrating the nonnegative pair differences (x²−s²)(W(x)−W(s)). Thus B ≤ z² I. Since y=N/W≤z, J+y(1) ≤ z(1+I)/2. The [finite proof](EchoEnergy.lean) gives these inequalities and the bound on JB for normalized shells with mean angular weight one. For example on a shell [a,b] take weight b−a and angular weight a²+ab+b². Passing from samples to a smooth source still requires error control. This elementary bound alone gives F < 3.698.

A stronger estimate uses the same ordering. Write t = ∫3x²(W−1) ≤ zI−1 < .249. For t>0 express W−1 as the average of the steps

    fᵣ(x) = t 1{x≥r}/(1−r³)    with probability (1−r³) dW(r)/t.

Integration in the opposite order proves normalization. For regular profiles there is no endpoint atom. The function f²/(1+f) is convex for f≥0. Its integral for one step is

    t² / [(1+r+r²)(1−r³+t)] ≤ t/3,

since the denominator minus 3t equals (1−r)[(1+r+r²)²−(2+r)t] ≥ 0 for t≤1/2. Averaging proves ∫(W+1/W−2) ≤ t/3, also true at t=0. The constant 1/3 is approached by steps near the rim. Finally U+1/U−W−1/W = (N−1)(1/W−W/N) ≤ (z−1)²/z. Therefore

    J + y(1) ≤ 1 + (zI−1)/6 + (z−1)²/(2z) < 1.04146.

[Lean also checks the two scalar inequalities](EchoStep.lean) for the step and lapse penalty. The averaging and geometric arguments above are analytic, with [independent checks](test_echo_energy.py).

| Clock of 12 | Travel below | Additional delay required | Largest e allowed with at most one count of delay |
|---|---:|---:|---:|
| Changed | 3.414 | > .586 | .14838 |
| Flat reference at matched volume | 2.914 | > 1.086 | .12664 |

In both rows e refers to the **changed** preparation. The common volume connects the flat round trip to its energy. The last ceiling is below .1304016. These exclusions also apply to identifying e with the lapse-weighted source ∫(N/z)ρ dV times τ when ρ≥0, since that integral can only be smaller. Even for signed ρ, if N is nondecreasing, integration by parts gives the weighted J plus y(1) as ∫(W+N²/W)/(2z) + ∫x N′ y/z. Use W≥1 and y≤N to bound this by z + t/(6z), still below 1.049. The flat trip remains below three.

## A held angular test, allowing two counts of waiting

Keep the flat reference comparison and allow up to two extra counts. Thus F★ > 2. The proper-energy identification forces y(1) < .32653 and h = 1−y(1)² > .89338. In a [transparent static vacuum annulus](../row_27/exterior.md) the predicted clock ratio Q from R to 2R exceeds 2.278. This requires zero background and no extra surface source at the rim.

A second comparison needs no clock at 2R. A null ray launched outwards at sine s has local sine s √[(1−h/x)/(1−h)] / x. For h>2/3 this peaks at x=3h/2. Reaching 2R directly requires s < (3√3/2)h√(1−h). Our upper limit on y(1) therefore requires s < .758. Conversely a **direct arrival at launch sine at least .8** would imply y(1) > 2 sin(arcsin(.8)/3)/√3 > .35125. This lower bound also holds for h≤2/3. With the proposed area calibration and F★>2, that single arrival would imply **Eτ < .12574**, below the .1304016 from the duration action. Absence alone would be ambiguous. No such outer station has been identified on this preparation.

## A two-sided measurement of proper energy

If observers measure both bearings on an oblique escaping ray (sin θ₁>0), Q = 2 sin θ₂ / sin θ₁. In this vacuum y(1) = 1/√(2Q²−1). For a lower bound on J use

    (1−x²/2)U + 1/U ≥ 2√(1−x²/2),
    J + y(1) ≥ I/12 + (2+π)/(4√2) > 1.01132.

The last number uses [I > 1.22895](lapse_volume.md). If bearings bound the rim slope by [y₋,y₊] and the flat flight lies in [F₋,F₊] with F₋>0, substitute in Eτ = 4K J/(π√(C C★) F★). At the stated contrast resolution

    .3633604 (1.01132−y₊)/F₊ ≤ Eτ ≤ .3643370 (1.04146−y₋)/F₋.

Use y₊ ≤ z/I from radial ordering. An actual reading needs an independent optical calibration and source identification. Inverting an assumed Einstein law cannot validate its strength for OW-26. A forward test must keep the angles out of the source calibration.

## How sampling changes the answer

For a mathematical control take U = 1 + a x²/(x²+.001²) + b x^50000 and log N = .0012495 x^1000000. Choose a and b from the nominal I and U(1)=50. Both are positive. The rim log-lapse derivative equals (50²−1)/2, matching a vacuum exterior. This deliberately extreme profile has W increasing. Set R/τ from J and the nominal e. It yields flat and changed flight times in [2.768,2.774] and [3.178,3.189]. The check bounds the mean of y below by 1/∫U and above by splitting at x=.01. It also integrates the profile directly. With the synthetic exterior slope and flat flight interval, the inverse calculation encloses the input .1316583 between .13009 and .13396.

Put 16 at the optical midpoint. Choose aligned starts in this example only. In units of rim ticks the three clocks mark k, r k and z k for 12, 16 and 0 respectively, with 1 ≤ r ≤ z. A leg takes d = F/4, using the appropriate round trip and z for each preparation. Let 16 receive on its next tick k. Dispatch towards 0 at k+.165 and towards 12 at zk. These supplied appointments fall at or after sampling and before the next tick through k=130. They give constant total lag for like-phase launches in each direction.

* A launch by 12 at even s registers at 0 in bin ⌈(s+1+.165+d)/z⌉. The first is 2.
* A launch by 0 at s waits for B if s is even. It registers at 12 in bin ⌈(s+2−(s mod 2))z+d⌉. The three replies at s=2,3,4 arrive in bins 5,5,7.

The [check](test_echo_energy.py) also recovers all six independent tag bins, including the 128-count interval. The return at 4z+d includes 4z−3d counts outside propagation, about 1.92 on the flat comparison and 1.62 on the changed one. This timing example supplies neither the colour probabilities nor the identification of either signal with light.

The next test needs an independent bound on the **total extra delay in the flat reference**, including formation, relay, waiting, response and detection. Resolving a calibrated direct arrival at a specified bearing would provide a separate check. Neither the information ceiling nor the repeat rate supplies the directional stress or the common clock and light geometry on its own.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.echo_energy"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_echo_energy"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/EchoEnergy.lean)
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/EchoStep.lean)
~~~
