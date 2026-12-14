# The finite packet has a measurable correction to the translating-mode price

**The correction equals the second difference of the spread of the local scores.** On the rounded three-upper preparation, a translating-mode estimate predicts .60030528 for the sum of active odd frequencies over the first two alternating layers. Direct evaluation gives .60014622. The difference is small but strictly nonzero. A control with three separated replies gives exact agreement for one sweep.

[Integer replay](stress_packet.py) · [Fractions](stress_packet.json) · [Independent sign test](test_stress_packet.py) · [Local balance](stress_balance.md) · [Translating mode proof](stress_motion.md) · [Scalar proof](StressBalance.lean)

## Which clocks and detectors?

Use the [TRIO preparation](../calibration/TRIO.md) and the [registered release](../calibration/RELEASE.md) on 457 Level 202 holders from 1557807087 to 1557806862. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are follow-up simulations. Three neutral uppers move among vacancies with zero electric readings and held exterior. All holders count continuing records from release including waits.

The [priority conversion](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts) uses an inverse prefix before release and the forward prefix as a 17-layer terminal analyser. Take fresh copies at counts 0, 7 and 14. After alignment these are alternating layers t = 0, 2 and 4. At counts 0 and 7 another copy can receive one extra even layer in the detector to reach t = 1 and 3. The experiment reads **aligned signs**. The controller time is separate. A sum of the costs incurred during the seven actual counts is a different reading.

Before each layer read the [local signs](source_transport.md#1-and-2a--what-flows). On the triple centred at site i, let qᵢ be the odd probability on its active pair plus twice the odd probability on the other pair after the isolated active turn. Use separate copies, interfering idle with full exchange and erasing the arm label. Let mᵢ equal +qᵢ if the active pair starts on the left neighbour and −qᵢ otherwise. The preparation is protected from the ends throughout these stops. Write

    Q = Σ qᵢ,    P = Σ mᵢ,    dₜ = sum of odd probabilities on the active matching,
    Dₜ = dₜ + dₜ₊₁,    Vₜ = Σ i²qᵢ / Q − (Σ i qᵢ / Q)².

All sums concern mean frequencies including every preparation. V is the variance of the normalized score profile. It does not assign a path to a constituent. Charge readings alone cannot distinguish an upper from a vacancy.

## An exact finite identity

Assume Q > 0 and the end signs and fluxes vanish over the interval. For step t let J and K be the signed energy and momentum currents at each cut from the local balance. With primes denoting the next layer, those identities give

    qᵢ′ − qᵢ = Jᵢ₋₁/₂ − Jᵢ₊₁/₂,    mᵢ′ − mᵢ = Kᵢ₋₁/₂ − Kᵢ₊₁/₂,
    mᵢ′ + mᵢ = Jᵢ₋₁/₂ + Jᵢ₊₁/₂,    Σ K = Q − 4dₜ.

In the last equality each active sign enters the local trace at both ends of its pair. Hence Q and P are constant and the score centre advances by v = P/Q per layer, as in the [first-moment test](../transfer/shell.md#speed-without-a-global-clock). Let M₂ = Σ i²qᵢ and Y = Σ i mᵢ. Summation across the cuts gives M₂′ − M₂ = Y′ + Y, since a current between i and i+1 has weight 2i+1. Also Y′ − Y = Σ K. Taking another difference and subtracting the squared centre gives

    Q (Vₜ₊₂ − 2Vₜ₊₁ + Vₜ)/2 = Q − 2Dₜ − P²/Q = Rₜ.

The layer-averaged longitudinal stress is Q − 2Dₜ in this convention. Its equality to vP therefore requires Rₜ = 0. If only complete sweeps are sampled, (V₄ − 2V₂ + V₀)/8 equals (R₀ + 2R₁ + R₂)/(4Q). This is a finite identity. A plane wave with infinite spatial variance needs a separate argument.

## What the packet gives

The [exact mode](../../research/tie_price/README.md#price-on-the-exact-modes) estimate with the packet's two bank readings a = Q−P and b = Q+P would give D = ab/(a+b) = .6003052795. Here Q = 1.3339472437 and v = .3161589637 sites per aligned layer.

| Start t | Dₜ | Rₜ |
|---:|---:|---:|
| 0 | .6001462164 | .0003181263 |
| 1 | .6002330268 | .0001445053 |
| 2 | .6001662201 | .0002781188 |
| 3 | .6002268314 | .0001568961 |

At registered counts 0, 7 and 14, V is 1344.287616, 1344.288714 and 1344.291138. Their second difference divided by eight is .0001659091. The tests compare the first three corrections with the spreads as exact fractions. For a direct R estimate, absolute error ε per sign probability costs at most 1369ε each in Q and P, and 456ε in D. On positive scores with |P| ≤ Q the absolute derivatives in R are at most two each. Thus 10⁻⁸ per frequency would suffice to resolve all four corrections via the sign sums. This is a required precision, with no claim to that sampling accuracy.

The replay propagates the rounded 24-vacancy-cutoff launch with integer complex components, multiplying by eight per layer to clear denominators. After launch no gap is cut off. For the 100 translated terms it sums all cross products at matching exterior and centre, including their first and second spatial moments. A separate direct first-sweep check applies each pair turn and evaluates full-swap differences. Even turns preserve each occupied cell and an odd test changes the first cell by at most one. One-cell and two-adjacent-cell launches thus fix this quadratic form for the whole taper.

**Separated control.** At offsets 104, 168 and 232 prepare independent five-site waves (1,i,−2,0,i)/√7, one upper per wave and vacancies elsewhere. Their cones do not meet in this test. With the same detector Q = 75/7, P = 45/7. The four active sums are 3/2, 27/14, 9/7 and 12/7. The first sweep has R₀ = 0 exactly, the next has R₂ = 6/7. This control tests the equality alone. It has a different speed and price from the rounded triple.

The result concerns longitudinal exchange scores on this calibrated guide. No physical stress, boost calibration, binding or rest mass follows from a vanishing correction alone. The matched action and observer geometry required for the [Einstein chain](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) remain separate premises.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.stress_packet"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_stress_packet"
~~~
