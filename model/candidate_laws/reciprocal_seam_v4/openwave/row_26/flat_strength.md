# Predict the pull before measuring any falling body

**One flat calibration suffices for a conditional prediction.** At twice the flat radius the initial inward area-radius acceleration, multiplied by one proper tick, would be between .001627 and .001706. A different zero for the area reading allows less than .000157 with the same material readings and the same flat radius. The experiment still needs an independent test of that zero.

[Relaxing exterior vacuum](one_echo.md) gives a timing and distance test. [A different continuation](same_interior.md) keeps the entire interior fixed and removes the far pull.

**Two follow-ups.** [The long clock comparison](rim_tide.md) tests how smoothly this source can join a vacuum exterior. [Combining independent copies](product_zero.md) explains why the entropy test alone does not fix the strength.

[Calculation](flat_strength.py) · [Receipt](flat_strength.json) · [Checks](test_flat_strength.py) · [Static comparison](../row_27/exterior.md#predict-the-boundary-from-the-source)

## Prepare a small change without fitting a pull

Use [the same simulated Level 1 path](finite_surplus.md#two-readings), 0–16–12. The receipt pins release, manifest, seed, addresses and three input hashes. Prepare the supported mixture with weights .99 reference and .01 uniform. Keep no record of which preparation. Count the continuing visits from release, including waits. The receiver at 16 repeats its colour with probability .69382145. The [pooled contrast](prompt_balance.md) between 0 and 12 is .20926783. The comparison uses independent copies. The check also runs the mixed preparation directly.

Estimate slopes on the **undiluted** endpoints and use linearity of the joint frequencies. For repeat rates r, contrasts C, reference ★ and uniform 1, put t=.01. At .0001 absolute error per endpoint frequency, assuming exact gain and mixing,

    e = 2πt(r★−r₁) ∈ (.001304,.001330) radians per count,
    Cₜ = (1−t)C★ + t C₁,     Pₜ = 2K/Cₜ,     P★ ∈ (.61213,.61390) nats.

The action error is 4πt times .0001. The two contrasts each allow .0003. Estimating the small difference directly with the original precision would cost more. K comes from [independent colour comparisons](prompt_balance.md#fix-the-instrument-before-the-trial). It uses neither a release trajectory nor any clock or bearing of a gravitational probe.

## What fixes the strength

Try the [static spherical hypotheses](echo_energy.md#eliminate-the-unknown-radius), including regular centre, matched volumes, no background or missed surface source, radial null convergence, nonnegative material density and a vacuum exterior. Require a single physical source for the mixed preparation, including apparatus. Averaging outcomes on two already different geometries would not suffice. Use c = ℏ = 1. Identify e with proper integrated energy E times the common tick unit τ, including conversion of 16's action to 12's unit. Independently identify P = ηA **including its zero**, with the same η in the [regional theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159-L1209).

Let L = R★/τ, where R★ is the flat areal radius. The [flat reply bin](echo_energy.md) gives 1 < L ≤ 2.5 only if its total nonflight delay lies in [0,2]. Require 1 ≤ z ≤ 129/128 on the mixture under the [equal-phase clock assumptions](../row_27/tag_intervals.md#what-bounds-a-clock-ratio). The [direct mixed trial](test_flat_strength.py) starts 0's two tags at counts 0 and 128 and retains both outcomes at 12's first test. The match frequencies first differ from blank (1/3) at counts 3 and 131, reaching .472845 and .485884. Omitting the first test changes the last reading to .490942. The separation of 128 counts is an outcome. Its conversion to the bound on z requires proper tick calibration, one-bin detection and unchanged propagation and apparatus delays between like-phase sends.

    G = 1/(4η),    G/τ² = π L²/P★ > 5.117,     k = R/R★ = √(C★/Cₜ) > .99923.

In particular a Planck time per continuing count would require G/τ² = 1, incompatible with this calibration. The [registered counts](../../SPEC.md#which-clock-and-which-order) do not establish that unit. Converting [Level 202 area](../row_28/census.md) in assumed Planck units cannot independently determine it here.

The active mass in the first integral is M = ∫ yρ dV for y = dr/dℓ. To bound it without fitting a density profile use the [proper-energy identity](echo_energy.md#eliminate-the-unknown-radius),

    J = π L e/(kP★) = ½∫₀¹ (1/y + y) dx − y(R) < .01707.

Thus y(R) ≥ 1−J. Since N/y is nondecreasing with 1 ≤ N ≤ z, y ≥ (1−J)/z throughout. Nonnegative density gives y ≤ 1 by the regular rest integral. Consequently .9753 < M/E ≤ 1. This step keeps the proper and active masses distinct.

## Two held observations

Survey stations at R★ and 2R★ in the changed geometry. Both are exterior since k<1. At x R★, x≥1, a probe released from rest measures j = −d²r/dτ_probe² on its own clock by the [area-radius procedure](directions.md#what-reaches-the-released-body). In the exact static limit,

    .006508 < x² τ j = π e (M/E)/P★ < .006822.

The unknown length cancels. Initial acceleration in local proper distance would have another factor. As t tends to zero on a smooth flat branch, M/E tends to one. The initial slope x² τ dj/dt is then π(de/dt)/P★.

Send two identified outward pulses at launch sine 1/2 between those stations. For u = GM/R★ = L x² τ j, the [same direct ray](../row_27/exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect) gives

    1.00329 < Q = √((1−u)/(1−2u)) = 4 sin θ₂ < 1.00880.

Q is the received proper interval divided by the emitted interval. Since u<.018 the ray cannot turn. Its azimuthal change exceeds the flat value by at least ((1−2u)^(−1/2)−1)(π/6−arcsin(1/4)) from the impact parameter and the larger local sine along the ray. Its final angle increases by at least (Q−1)/4. The full bend exceeds .00260 radians. These predictions allow the specified rate errors, with all geometric and instrumental identifications exact. No such stations or free probes have been measured on this path.

## A control that preserves the measured slopes

At the [reference](patch_charge.md), dS/d(Eτ) = 4s/π ≈ .7004 because the full entropy slope is 2s per unit odd frequency and the energy slope is π/2. If the [flat ball kernel](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1126-L1133) applies to that source, this ratio is πL times its energy-weighted mean of 1−x² for x = r/R★. A homogeneous source would give 2πL/5 > 1.25. Even granting the kernel, the radial distribution matters.

For a synthetic check take L = 26s/π², about 1.4491, compatible with the kernel for a first variation proportional to x⁸ in density (mean 2/13). Compare ηA = P+b at b=0 and b=πL²−P★. The same constant added on both preparations preserves entropy stationarity and all measured contrasts. The second choice gives G/τ²=1. For **each** choice replace P by P+b in the radius and J formulas. On the changed ball use X = r/R and

    U = 1/y = 1 + (k⁻³−1)[(1−w)13X¹⁰/3 + 5wX¹²],    0 ≤ w ≤ 1,
    log N = (U(1)²−1)X¹⁶/32.

These profiles have the required volume, nonnegative density, increasing NU and vacuum-matched rim lapse derivative. At w=0 write D=U(1)−1. Then J ≤ D/(1+D)+D²/42 by integrating (U−1)²/(2U). At w=1 use J ≥ 1−1/U(1). These endpoints bracket the required J in both cases. The checks solve for w and verify the sampled relay bins. They construct the finite comparisons, without inferring a source family from the calibration.

At the nominal inputs the second profile gives x² τ j < .000627. Both profiles are mathematical controls.

## One more flat comparison removes the unknown zero

Survey a second flat reference at radius λR★ with λ ≠ 1. Require that exactly the same instrument, gain, η and additive offset apply **across volumes**. Then

    ηA★ = (P₂−P★)/(λ²−1).

Substitute this quantity for P★ and 1+(Pₜ−P★)/(ηA★) for k². The acceleration coefficient requires just the ratio λ. Reporting G/τ² separately also needs L. This procedure uses no gravitational response.

Try λ = 1.10. A Planck tick with L>1 would require P₂−P★ > .21π > .659 for **any** common offset. Yet on this register the averaged first-arrival contrast (1+3p)/8 is at least 1/8. Thus P₂−P★ ≤ 16K−P★ < .413. With zero offset the prediction is instead C₂=C★/1.21 ≈ .17269, attainable as a colour reading by mixing the symmetric and high branches. A prepared colour reading does not establish a flat ball of the specified radius. No such calibrated second volume is yet identified. A volume-dependent offset would defeat this test.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.flat_strength"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_flat_strength"
~~~
