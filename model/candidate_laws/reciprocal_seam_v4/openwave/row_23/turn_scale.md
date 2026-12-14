# Calibrate a contact without assuming the shortest rotation

**Two price changes on the same contact resolve the exchange angle.** At the precision below they give .78539810 to .78539822 radians per active count, allowing positive rates up to 1700π. They predict a third exchange probability and parked phases on two separately measured channels after 128 counts. The [earlier ratio](held_scale.md) alone permits all common rescalings.

[Readings](turn_scale.json) · [Replay and inversion](turn_scale.py) · [Independent checks](test_turn_scale.py) · [Local law](../../SPEC.md#the-local-comparison)

## 2a · Record the incoming order once

Use [lottery A](transfer_range.md) on the ten holders from 1557806147 through 1557806862 for each companion at 9. These are simulated follow-ups on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the N launch, exchange 8 held after the transfer, zero exterior, parked faces, writes and waits. The apparatus supplies the path preparation, aligned start and comparison settings.

Holders 1557806851 and 1557806850 at 7 and 8 count continuing records from the agreed pulse origin just before A. After A record s = +1 for upper left and −1 for upper right when there is exactly one upper. Keep the entering cut e and the other charge q in thirds. Tag d = q(2e+q), the increase in squared cut from left upper to right upper. The earlier ±i pulse on the upper at 8 can be omitted since it commutes through A and is constant on each measured order.

After B at count two ask whether the order flipped. On equivalent fresh attempts ask for the full exchange sign including its write and multiply by the initial s. Let M, P, X be the event frequency, joint flip frequency and signed mean for d. A missing companion or tag contributes zero throughout. This diagnostic records the initial order and therefore consumes the coherence used in the separate propagation test.

| Companion | d | M | P | X | P/M |
|---|---:|---:|---:|---:|---:|
| Colour | −3 | .279675201 | .139828216 | −.004945412 | .499966446 |
| Lower | 5 | .027841744 | .013918277 | .000820431 | .499906798 |
| Lower | −27 | .000976557 | .000485630 | −.000154581 | .497287885 |

Within either order the spectator evolution cancels. Exchanging the upper changes only the internal cut. All the tags except order commute through B. The two-order generator up to a scalar is χd R − g S, where R selects right upper and S swaps the orders. Conservation of its mean gives X = d r P with r = χ/g, since the initial mean sign is zero and the change of right occupancy is s times the flip rate. Squaring the traceless part gives

    hⱼ = √(1+j²r²/4),     P/M = sin²(g hⱼ)/hⱼ²,     j = |d|.

These identities hold for either incoming order and every hidden age. With only the colour companion the two lower tags have zero support. That preparation cannot resolve the rotation count by this comparison.

## Finite accuracy and the rotation ambiguity

Use only M,P,X at −3 and M,P at 5. Allow absolute error 10⁻⁸ per reported mean including rounding, exact operations and a common positive g and common χ on the two tags. This is a resolution requirement on simulated probabilities. Take r from X/(−3P). Form the folded angles a,b for j=3,5 respectively by asin(hⱼ√(P/M)). Endpoint propagation gives

    .01178923 < r < .01178928,
    .000217 < b−a < .000219.

The actual angles have form nπ ± a and mπ ± b. Their difference is positive. For 0 < g ≤ 1700π it is at most 1700π(h₅−h₃) < 1.49, below both a+b and π−a−b. Thus the only possible difference is b−a. Divide by h₅−h₃ to get .783 < g < .788. This places the first angle below π/2, so g = a/h₃. The [inversion](turn_scale.py) takes interval endpoints, using that h₅−h₃ increases with positive r. It yields the headline interval and .009259239 < χ < .009259280. Values are numerical with the displayed bounds rounded out. The search ceiling is supplied for this sensitivity check.

**Exact registered probabilities have no second positive solution at any rate.** Suppose g′ with the same ratio reproduced both flips. Write g′ = sⱼ g + nⱼπ/hⱼ with sⱼ = ±1. For equal signs a nonzero turn requires h₃/h₅ rational. This is impossible since its square is a nonconstant rational fractional linear function of the transcendental r² = 1/(27π)². For opposite signs, g = π/4 implies n₃/h₃ − n₅/h₅ = ±1/2. Setting A = h₃² and B = h₅², squaring twice gives

    (n₃²B + n₅²A − AB/4)² − 4 n₃² n₅² AB = 0.

This rational polynomial in r² is nonzero at zero since two integers cannot sum or differ by 1/2. Hence it cannot vanish at the registered transcendental argument. The exact proof uses the declared coefficients to check identifiability. The finite inversion uses neither coefficient. Arbitrarily accurate approximate aliases still exist at unbounded rates by approximating h₅/h₃ by rationals and adding integer multiples of π/h₃ to g at fixed r.

## Comparisons left out of the inversion

* **Third price.** The predicted flip fraction at −27 is .4972877 to .4972881. Compare the measured P against this fraction times M with both measurement errors. The nominal rate agrees. Multiply the entire B generator by 1 + π/√((π/4)²+(3/216)²), keeping the same routing and alphabet. This inserts a full probability period at −3. Both training readings there agree exactly. At 5 the joint flip rate rises by .00002428. At −27 it exceeds the prediction times M by over .000037. Even twice the joint error allowance of 2×10⁻⁸ is smaller.
* **Separate clock.** Transfer the inferred electric coefficient to the [parked end comparison](scale_probe.md#an-independent-reference-and-a-control) at holders 8 and 9. With exchange 7 also held, at 32 sweeps predict exp(−128iχk²) for companion charges k = −3,1 in thirds. The predicted phase at −3 is the ninth power of the one at 1. The deposited two-sign scores are −.323009 + .946396i and .376125 − .926569i. The [test](test_turn_scale.py) uses the original joint frequencies. From the χ interval midpoint the worst combined error is below .000024, using 128×9 times the half width and 4√2 × 10⁻⁸ per complex score. The earlier added .15Q² phase per sweep, Q = −k/3, misses both by more than .5 in complex distance.

These are consistency tests on explored preparations. They connect active and waiting prices on this guide. A common shift of all alternatives stays invisible. The angle calibrates one local interaction per matched count. Establishing an intrinsic change with independently measured momentum transfer and predicting its onset from the lightest free charge remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.turn_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_turn_scale"
~~~
