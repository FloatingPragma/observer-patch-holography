# Three radial averages predict a tilted echo and its bearing

**A clock survey can replace the vacuum lapse assumption.** Given the [shell response](../row_26/shell_action.md), three averages of radial timings predict where an outward pulse reaches the outer ring and how long its round trip takes. A radial clock comparison at the ring adds the local arrival angle. The prediction allows arbitrary smooth radial changes of mass and lapse. The Level 4 experiment supplies the material input. The clock survey, identification of proper regions and tilted light test are prospective.

[Calculation](clock_bearing.py) · [Source coefficients and synthetic controls](clock_bearing.json) · [Direct geodesic tests](test_clock_bearing.py)

## 2a · One measured coefficient

On the Level 4 path 291–290–481–483–480, use the [same pulse and idle reference](../row_26/mechanical.md) and [regional registers](../row_26/regional.md). These are simulated releases on seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The receipt pins the input by digest. All slopes δ are per unit fraction mixed into idle without recording that label. The quantity carried into the prediction is

    C = 3 δH₃ − 2 δH₂ = 3s δQ/19.

It is .00254733 nats for 480 or 291, .00414913 for 290 and zero for the matched redistribution. The first contact gains equal exchange action for those three single-site pulses.

## 2b · An independent survey

Assume the [fixed-volume correspondence](../row_26/shell_action.md#2b--eliminate-the-unknown-interior) for these entropy slopes with a common flat reference, positive area coefficient η and length unit L. It gives the first-order spatial constraint below. Write x = r/L for circumferential radius in L units, f = (dr/dℓ)² for radial proper distance ℓ, and h = δ(1/√f) = δm(xL)/(xL). Then

    (2/5) ∫₂³ x² h(x) dx = μ = C/(20πηL²).

For the **light test** hold the stations at fixed areal radii x, independently surveyed, even when the fixed-volume entropy boundaries move. Use the same smooth static spherical metric with time factor −N², a stationary response to the prepared material, matched proper-clock units and the [direct null comparison](exterior.md#the-records). Take c = 1. Use Inner at 2, a cross-calibrated ring at 3 and separate trials at intermediate stations. Align each comparison by pulse identifiers. Subtract independently calibrated reflection and service delays. Require the return ray to retrace its outward path. A sweep of the five-holder apparatus has no assigned proper duration here.

At a uniformly chosen x strictly between 2 and 3, record

* t(x), the slope of the radial echo time on Inner's clock divided by 2L,
* n(x), the slope of the logarithm of received over emitted proper interval for two identified radial signals, equal to δ log[N(x)/N(2)].

The three scores are means over this same lottery with all trials retained. The protocol requires reliable arrivals. No spatial derivative of a reading is needed.

    I = ∫ x(2t − xn)/9 dx
    J = ∫ (t + xn)/(x²−1)^(3/2) dx
    K = ∫ (2−1/x²)(t + xn)/(x²−1)^(3/2) dx

All integrals run from 2 to 3. Radial propagation gives t′ = h−n and t(2) = 0. Integrating x²(t′+n) by parts gives the held radial endpoint slope

    t(3) = 5μ/18 + I.

## Hold back a different ray

Launch at sine 1/2 to the outward radial. Compare the slope T of the round-trip proper time divided by 2L at Inner and the slope Φ of the independently surveyed angular separation to the receiving station. The receiver can change between trials. Stay on one unturned branch. Set A(x)=x/√(x²−1), U(x)=1/[x√(x²−1)]. The predictions are

    T = A(3) t(3) + J,       Φ = U(3) t(3) + K.

Indeed at finite displacement write z=N(x)/N(2), q=z/x. The outbound integrands for time and angular separation are respectively

    1/[z √f √(1−q²)],       q/[x √f √(1−q²)].

Each equals F(x/z)/(z√f) with F=A or U. Its variation is F t′ − x F′ n. Integration by parts gives the two formulas. A separate **radial** spacing comparison n(3) predicts the tilted arrival angle slope n(3)/√8 from sin θ = z(3)/3. The full bend slope B, using sweep plus arrival minus launch angle, is Φ + n(3)/√8. Neither tilted reading supplies a parameter to the other.

In particular the normalized residuals obey

    (T−J)/A(3) − I = (Φ−K)/U(3) − I = C/(72πηL²).

After multiplying by ηL² they are .00001126166 for an end pulse and .00001834317 at 290. Their **ratio is 1.628816** in interior-to-end order, even comparing time in one trial with angle in the other. This ratio needs no fitted coupling. At absolute error 10⁻⁶ per material repeat, allowing receipt rounding, the [score error](../row_26/shell_action.md#a-calibration-we-can-test-already) gives a ratio between 1.619 and 1.639. Equal first-contact gains alone would predict equal residuals under a common proportional conversion.

The three radial averages alone cannot replace C for arbitrary profiles. Even setting n = 0, recovery of t(3) from those three linear readings on the vector space of smooth t vanishing near 2 would imply linear recovery, by factoring through their image. Smooth unit-height bumps at 3 with shrinking width defeat every such combination. More detailed measurements, such as the entire radial echo function up to 3, could supply the endpoint separately.

**Resolution.** Suppose each timing or angle slope has absolute error at most ε, uniformly for the radial functions. Then I costs (5/9+19/27)ε and each of J,K costs at most 4[F(2)−F(3)]ε. The residual error is below 2.557ε in time and 15.543ε in angular separation, or 18.543ε replacing Φ by B−n(3)/√8. Include sampling, interpolation, radius and clock calibration errors or bound them separately. These are slope tests. Finite changes need a remainder allowance.

## What a single endpoint comparison misses

For a synthetic control set μ=1 and take d = −30 or +30. Put w = [(x−2)³(3−x)³]′/x². For small displacement e choose

    f = 1−2e(1/x + d w),     N = √[(1−2e/x)/f] exp(−160e w).

Both choices have the same μ because ∫ x² w = 0. The enclosed mass slopes 1+d xw are positive since |xw| ≤ 3/(50√5). They can use identical interiors. Local density and stress changes may have either sign. Both endpoint clock ratios equal one. Even the **entire radial echo curve** agrees exactly, because N√f is independent of d. Yet n=(d−160)w differs in the interior.

| d | Radial slope t(3) | Tilted slope T | Bend slope B in radians |
|---:|---:|---:|---:|
| −30 | .55576131 | .53609049 | −.02502450 |
| +30 | .55576131 | .56481641 | +.02538683 |

The tests propagate both finite metrics before differencing, and recover the earlier vacuum and frozen-clock controls. The receipt scales numerical outputs by 10¹². The angular sign is undetermined without the extra survey or an equivalent premise. The [regional Einstein hypotheses](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) remain to be established on this material. The follow-up establishes no gravitational propagation, measured area or proper clock on Level 4.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.clock_bearing"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_clock_bearing"
~~~
