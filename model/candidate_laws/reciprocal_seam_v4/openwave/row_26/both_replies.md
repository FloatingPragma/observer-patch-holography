# How much slack can the relay have?

**A second return on the same path makes the zero area offset much harder to maintain.** If the two flat replies spend at most two counts outside propagation on average, the mean time left for 16 to receive and register an incoming tag must be below **.022 tick**. A single confirmed first-bin arrival at 16 with a .05-tick physical hold on one sender would rule that out. The present appointments do not measure such a hold. [Three overlapping relays](shared_relays.md) test the same timing budget without a fractional release gate.

[Simulation](both_replies.py) · [Receipt](both_replies.json) · [Checks](test_both_replies.py) · [Density and clock test](dominant_rim.md) · [First reply](../row_27/return_time.md)

## 2a · Ask 12 to answer too

Use the same Level 1 reference and full uniform preparation on 0–16–12, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. The order stays A (16–12), B (0–16). Compare continuing counts from release.

* In the original experiment 12 launches at 0 and 0 reads at 2. For the reverse trial run the first A untouched. Observer 0 launches at **1** and 12 tests for its independent random colour at **3**. Observer 16 makes no intermediate colour measurement.
* On a hit 12 gives the reply tag or blank after zero, one or two visits. Test for the reply at 0 on fresh copies. Compare the reply choice contrast for a tagged launch minus that for a blank launch. Keep the denominator of all trials. Misses cancel since they are unaffected by reply choice.
* In separate single-hop trials both senders launch immediately before their first contact. The [direct readers](../row_27/reciprocity.md) already detect each tag at the other holder's next record in either direction. The blank and tag rates are 1/3 and 2/3. Both neighbouring contacts are replayed.

| Visits waited | 12 gets original reply | 0 gets reverse reply | Reference contrast | Uniform contrast |
|---|---:|---:|---:|---:|
| 0 | 5 | 6 | .029695 | .038862 |
| 1 | 5 | 6 | .029695 | .038862 |
| 2 | 7 | 8 | .027052 | .034255 |

Thus the elapsed **counts** agree. At .0001 error per joint rate the four-rate error is at most .0004. Through the first answer the receiver has just missed its own contact. One visit of waiting disappears. Integer changes of the launch, even randomized, only select appointments. The [registered rule](../../SPEC.md#which-clock-and-which-order) supplies neither an arrival phase within a visit nor a proper response time.

## 2b · Bound a delay without synchronizing clock origins

Take the [full-strength pressure test](dominant_rim.md) including the stationary source, common proper units, matched volume, action and area, dominant energy condition, pressure at the rim and paired clock assumptions. Interpret 0, 16 and 12 as stationary centre, intervening relay and rim. Calibrate the flat reference to one common proper tick per record with arbitrary local origins. Use a reciprocal direct radial path with no faster shortcut. Let dᵢ be the flat travel time from endpoint i to 16, L=d₀+d₁₂. Require the same timings on direct and reply copies. Assume the relay cannot send the final answer before its corresponding record boundary, even when it leaves no colour mark. This last **store and forward** assumption is a test of the physical implementation.

Let Pᵢ be elapsed flat time from endpoint i's actual launch boundary to 16's next record. Its reverse counterpart on that contact is 2−Pᵢ because the clock origins cancel. Define incoming and outgoing overheads at the two direct tests by

    aᵢ=Pᵢ−dᵢ ≥ 0,       bᵢ=2−Pᵢ−dᵢ ≥ 0.

These include every delay through the receiving record, including rounding. For the no-wait echo write 2L+Hᵢ for time to the **physical arrival** in (4,5] measured from launch. Hᵢ excludes that last rounding and includes all other waits. Use bars for equal averages over the two endpoint roles. Test the hypothesis H̄≤2. This is an additional calibration. It implies L>1 by the two replies, so the zero-offset [bound](dominant_rim.md#eliminate-unknown-profiles) L<1.022 applies.

The last relay visit starts three ticks after 16's first receipt, at count four in the original and five in the reverse. Consequently

    2L+Hᵢ ≥ Pᵢ+3+dᵢ,
    H̄ ≥ 3−L+ā = 4−3L/2−(b̄−ā)/2.

Thus **ā<.022 and b̄−ā>.934**. A common total processing and sampling lag for reciprocal direct transfers would force L≥4/3, excluding zero offset. Even mean directional asymmetry at most .93 would suffice. Equal colour probabilities do not prove equal lags. Equal delays on the two complete echoes alone do not suffice either.

A small held comparison could replace that symmetry assumption. Withhold a fresh unpredictable tag at **one** endpoint until at least .05 tick beyond its usual boundary. Require the same physical path and clock origins, with no preparation of the tag elsewhere. A resolved dependence of 16's next record on the tag implies aᵢ≥.05 by causality and hence ā≥.025. A miss would be inconclusive. This is a proposed independent time gate. A programmed colour phase or changing a whole visit does not supply a fractional delay.

## A second test using only stability of the appointments

Add a maximal lapse at the rim of the full preparation, as in the [optical bound](echo_energy.md). Let F be its one-way optical time in the same rim units. Define Pᵢ′ by the same two endpoint-to-relay intervals in that trial, allowing the clocks to change. The two direct successes require ΣPᵢ′≥F. The flat inequalities imply ΣPᵢ≤3L−2. Under zero offset,

    Σ(Pᵢ′−Pᵢ) ≥ F−3L+2 > .042 ticks.

The common calibrated setup would thus have to lengthen those intervals on average by **more than .021 tick**. This is about elapsed time to the reception records, including their phases. Matched record indices alone cannot establish that those intervals stayed fixed.

For the strict numerical bound use h=y(1), U=1/y, x=r/R and the [profile-free cap](dominant_rim.md#a-bound-at-the-rim). On x≤1−.00004, U−1≤b(h)−1, and ∫3x²(U−1) on this portion exceeds .22829 after allowing 3·.00004·5.5 for the last shell. On any h interval [α,β] take w=b(β)−1, since b increases over (.2915,.315). If w≤.22829 the interval is impossible. Otherwise choose r with w(1−r³)≤.22829. A step of height w on [r,1] then needs at most the available weighted integral. Since 3x² increases, moving weight to this outer step minimizes unweighted cost. Explicitly extend the inner excess by zero on the last shell and subtract the step. The difference is nonnegative below r and nonpositive above r. Its weighted integral is nonnegative and at most 3r² times its ordinary integral. Thus ∫U≥1+w(1−r).

The rim lapse bound now gives F/L ≥ (R/R★)∫U > .93[1+w(1−r)]. Use the decreasing upper bound on L from the same interval's α. The [rational check](both_replies.py) covers all 235 intervals of width .0001, rounding r upwards to .0001. This division encloses a scalar inequality, without sampling possible density profiles.

## Why the extra calibration matters

Use the [explicit interiors](dominant_rim.md#controls-that-pass-the-actual-timing-comparisons) but put 16 at the optical midpoint. In the flat trial take endpoint clocks at integer times and 16's clock at integers plus phase φ. Every transfer starts at a transmitting boundary. Receive on the first tick after arrival, then forward without further delay when the appointment allows. For one-way length L this gives aᵢ=1+φ−L/2, bᵢ=1−φ−L/2 and Hᵢ=4+φ−3L/2.

| Synthetic calibration | L | φ | Inbound overhead | Outbound overhead | Each H |
|---|---:|---:|---:|---:|---:|
| Zero offset | 1.001 | −.499 | .0005 | .9985 | 1.9995 |
| Planck tick | 1.35 | 0 | .325 | .325 | 1.975 |

In the zero-offset full trial shift 16's phase by 1.5(F−L), about .226. This keeps even the full echo delays within 10⁻¹² of the same 1.9995 at these early stops. Keep φ=0 on the Planck trial. The example lapse corrections through the long horizon are below .00002 tick. All sampled legs, replies and shifted waits fit both series. In the flat guard test a .05-tick withholding would miss the first bin for the zero-offset example and fit it for the Planck example.

These controls model the timing of dependence on settings. They do not implement a colour gate by sending classical messages. They show why the existing count and colour records alone supply no required upper bound on waiting. An independent guard, receiver-lag comparison or matched phase calibration could reject a joint identification. None independently fixes the absolute strength, geometry or the law.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.both_replies"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_both_replies"
~~~
