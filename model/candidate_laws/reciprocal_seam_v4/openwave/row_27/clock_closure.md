# What can two neighbouring clocks say about a tilted ray?

**The second signal remains detectable after either first answer.** At 290 and 291 the local pair clock changes by the same factor on the active visits. How a wait counts remains measurable in principle. If the two clock units keep the same ratio, the timing test below predicts zero change of relative lapse. Even with that zero, the proposed volume and curvature signs require a positive change in the swept angle of a tilted ray.

[Trial](clock_closure.py) · [Joint frequencies](clock_closure.json) · [Independent checks](test_clock_closure.py) · [Outer shell survey](clock_bearing.md)

## 2a · Two tags in a continuing history

Use the [live Level 4 release](../row_26/shared_relays.md) on 291–290–481–483–480, seed 2026120113, run `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Mix a fraction t of [uniform into reference](../row_26/regional.md), with the label forgotten. Use 0 ≤ t ≤ .01 for timing. This is a simulated follow-up with all four contacts active, aligned charts, supplied addressing and continuing record counts including waits.

* At 0, 290 sends a random sign on [one native ray](port_pulse.md) with the signed π/6 pulse. At 1, 291 uses the [weak detector](paired_tags.md) with ε = .002.
* At even D ≥ 2, 290 sends a fresh random sign. Now choose the original port or its opposite fairly and independently. At D+1, 291 tests the corresponding transported ray sharply. Retain both answers throughout. No feedback.

Neither new sign can influence an earlier local read. At D = 64 the later contrast exceeds .04 **in each of the four first sign and answer classes**, averaging over the new port. In the receipt, divide rates by 10¹¹. The indices of `joint_hit` are first sign, first answer, second port and second sign, positive or original first. Entries include the probability of the first answer.

**Why every separation works.** Take the negative launch hit rate minus the positive one. On the undisturbed rotation-invariant input the sharp contrast on either port is (1−3p)/6 > .0543 where p is the odd probability. The first weak read multiplies this by 2ε/(1+ε²), still above .000217. For each normalized first branch the computed Frobenius distance from the untouched input after that visit is below .01185 at both endpoint mixtures. The same bound holds between them by convexity of the norm on the unnormalized difference with the branch weight included. Unread evolution preserves the distance and the untouched trial repeats every sweep.

On the receiving pair the contrast effect is (X−Y)²S/2 for the two ray tests X,Y and the exchange S. It has squared Frobenius norm one. The opposite vertex has orthogonal ray and the two effects have inner product 1/2. Their average including the three spectators has norm √(27 × 3/4) = 4.5. Thus each conditional second contrast exceeds .0543 − 4.5 × .01185 > .00097. With one port this bound would fail. Errors under .0001 per conditional probability resolve both sends. The branch distance allowance is a numerical check of the preparation and apparatus. It does not bound disturbances of a putative gravitational field.

## Which clock calibration survives?

On fresh undisturbed copies measure [colour repeats](../row_26/local_gain.md) at both ends on the first visit and at 290 on the second. All three probabilities r agree, giving p = 3−4r. At t = 0, .01 and 1 the odd probabilities are .22387605, .22471421 and .30769231. If recalculated with the current pair reference, the [active modular magnitude](../row_26/pair_clock.md) is u(t) = π/[2s(t)], with s = log[(1−p)/(2p)]. This supplies a possible local unit. The release specifies no proper seconds.

Let g(t) be proper duration per sweep at 291 divided by that at 290. Suppose stationary propagation links the two signal events, with proper interval ratio z(t) equal to the lapse ratio. Allow independent epochs. Require each endpoint interval to agree with D counts within one count in its mean unit and net delay drift at most d receiver counts, including clock phase, apparatus and disturbance. Then

    (D−1−d)/(D+1) ≤ z/g ≤ (D+1+d)/(D−1).

If these hypotheses persist with fixed z,g at each t for arbitrarily large even D and d = o(D), then z = g. This limit is an additional premise. A finite D alone gives no derivative. If 290 times both visits by fixed multiples of u while 291 times one by u and has a fixed wait of baseline share w, then

    g(t)/g(0) = 1−w + w s(t)/s(0),
    δ log z = −.87693947 w.

Here δ denotes a derivative at t = 0. A wait scaling with u instead gives zero slope, as does a fixed ratio of units. Both are compatible with the observed appointments alone.

## 2b · A lower bound without a vacuum exterior

Test the [fixed-volume shell correspondence](../row_26/shell_action.md) for all three regional instruments at radii L, 2L, 3L about 481 in a common flat reference. Use **fixed areal stations** 290 and 291 at x = r/L = 1 and 2 for the light trial. This placement matches the proposed [regional positions](../row_26/regional.md) and needs independent confirmation. Assume the same regular static spherical geometry for the tags and ray. Write

    h = δ(dℓ/dr) = m(x)/x,       n = δ log[N(x)/N(1)],
    κ = s(0) p′(0)/(190 × 8πηL²).

Here m is the change in geometric mass in L units. Fixed-volume stationarity ηδA = −δH and the measured slopes proportional to 18,90,190 give

    ∫ x m(x) dx = κ times 18, 162, 390

on [0,1], [1,2], [2,3] respectively, by subtracting adjacent cumulative moments. Assume m nondecreasing from zero and n+h nondecreasing on [1,2]. These additional signs correspond to nonnegative linearized rest and radial null curvature balances about flat space. They have not been measured. Then m(1) ≥ 36κ, m(2) ≤ 156κ, so n(2) ≥ −42κ. The fixed wait model above requires **ηL² w < .000463**.

Hold out the angular separation of the point reached by an outgoing null ray at launch sine b = 1/2. Resolve the unturned branch. For a(x) = √(1−b²/x²), [direct propagation](clock_bearing.md) gives the sweep slope

    δΦ = b ∫₁² [h/a + n/a³] dx/x²
        ≥ b m(1) ∫₁² dx/(x²a³) − b³ ∫₁² m dx/(x⁵a³).

Indeed n ≥ m(1)−h. In the last integral the weight relative to x dx decreases, while m increases. Averaging the product is bounded above by multiplying the averages, as seen by integrating the product of their opposite-signed differences on two copies. Thus replace m there by its x-weighted mean 108κ. This gives

    δΦ > 7.2375κ,        δB = δΦ + n(2)/√15.

The full bend B includes the local arrival angle. With absolute repeat error 10⁻⁶ and rounding, ηL² δΦ > .00006986 and ηL² n(2) > −.0004056. A fixed clock ratio with the timing premises gives the same positive lower bound for the full bend. Finite changes need remainder bounds. No fitted coupling enters the sign.

**Failure control.** In units κ = 1 the script uses increasing h through 2 with the two required volume moments. The test extends m to realize the third. Compare n = 0 and n = 2000 [4(x−1)(2−x)]³(2x−3). They give identical endpoint spacing and radial echo slopes, yet bend slopes +18.0975 and −5.5780. The second violates the radial null sign. No actual optical path, proper lapse, matched volumes or curvature balances have been inferred from these colour records.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.clock_closure"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_clock_closure"
~~~
