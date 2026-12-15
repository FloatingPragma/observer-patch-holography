# Pressure from ordinary switches at 290

**The two neighbours of 290 can help reconstruct its longitudinal pressure from the change in active price and local repeat readings.** They need no continuously adjustable displacement, coherent receiver or work store. The comparison works with all six holders live. Its correction terms matter. Two moving launches have identical zero net switch work on the middle four and pressures 0 and 1/2.

[Repeat frequencies](price_cycle.json) · [Calculation](price_cycle.py) · [Operator and detector checks](test_price_cycle.py) · [Independent face pressure](pair_pressure.md)

## 2a · The comparison

Use the [Level 4 guide](six_radii.md) 288–291–290–481–483–480, numbered 0 through 5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups with supplied preparations, fixed exterior and three equal-charge colours. Each holder counts continuing records including waits from the agreed release.

Call 12, 23 and 34 respectively a, b and c. In the first experiment only the middle four participate. Priorities 1,21,24 put c and a together in A and b alone in B. In the second experiment all six participate. B now also serves 01 and 45. Each schedule repeats. Compare the active A price at counts 0 and 2, just before the first and second A. Its increase divided by the odd gap 2g is W₄ or W₆. It can be negative.

For a link about to turn, its left holder measures its colour immediately before and after that turn in the same basis. Record the probability r of a repeat, averaged over the [four bases](one_visit.md). Every setting and stop uses fresh copies. Leave earlier visits unprobed. If p is the odd probability on the link, a common basis match on the incoming pair has probability (1−p)/2. The first measurement leaves the other letter unchanged conditionally on each result apart from the ordinary conditioning. An exchange changes the answer with probability sin²g on unequal letters. Hence r=1−sin²g (1+p)/2 and p=3−4r at the native turn. This determines active price even on coherent inputs.

Write h(t)=pₐ(t)+p_c(t) and d(t)=p₀₁(t)+p₄₅(t). In each experiment W=h(2)−h(0). The two exact readings of the same initial pressure S at 290 are

    S = W₄ + p_b(1) + [p_c(0)−pₐ(0)]/2,
    S = W₆/2 + p_b(1) + d(3) − d(1)/2 − pₐ(0).

The last readout needs three visits on the middle four or four with the ends live. Both formulas use the actual switching debit plus specified local readings. The net debit alone misses a measurable contribution.

| Contrast, first minus second | ΔW₄ | ΔW₆ | Δp_b(1) | ΔS |
|---|---:|---:|---:|---:|
| Coherent difference vs sum pointer | 71/2920 | 39/5840 | 39/2920 | 11/292 |
| Incoherent difference vs sum pointer | 0 | 0 | 0 | 0 |
| Positive rim launch vs reference | 1/36 | 1/72 | 0 | 1/36 |
| Same rim just after A vs reference, fresh A origin | −1/36 | −1/72 | 1/18 | 1/36 |
| Moving minus vs moving plus | 0 | 0 | 1/2 | 1/2 |

The [pointer](../row_19/shared_pointer.md) on 291 and 481 keeps every result. The incoherent control preserves the pointer answer frequencies for either question. The [rim](rim_information.md) uses t=1/12 or its negative, which reverses the changes. The entries ending in `_early` use the original launch. The later preparation takes the post-A input into a new A comparison. This tests timing sensitivity. The moving launch places the marker on sites 1 and 3 with relative phase ±i and equal weight.

Independent [live-contact fringes](../row_27/collision_phase.md) give the same S on all ten preparations. Thus the original coherent pointer predicts 11/1752 rungs for the contrast of the [supplied bank's two-phase slope](strain_bank.md), using ΔS/6. The price cycle measures its input independently of that bank. At absolute error ε per repeat mean, the errors per W, four-holder S and six-holder S are bounded by 16ε, 20ε and 28ε at the registered angle. Double these for contrasts. An error of 0.0001 resolves even the small six-holder work contrast. These are probability requirements. The receipt reports calculated probabilities to trillionths.

## 1 · Why a cycle measures this combination

For each active matching M the [registered generator](../../SPEC.md#switching-contacts) has exchange part 2g times the sum of its odd projectors P. The electric price stays constant on the three colours. A preserves its own price, as does B. Adding both changes when A switches to B and B back to A therefore gives exactly 2g W in angular price units or 12g W in the declared bridge work units. This is the net change on the guide. No compensating reservoir has been assumed.

Write Tₓ=(I+i Swapₓ)/(1+i), U=TₐT_c. From the [face rule](pair_pressure.md), S is the expectation of

    Tₐ† P_b Tₐ + T_c† P_b T_c − Pₐ.

For x=a or c, expanding both products and using the same outer swap on either side gives

    T_b† Pₓ T_b = Tₓ P_b Tₓ† + (Pₓ−P_b)/2.

Sum over x and conjugate through U. Its two disjoint factors cancel one at a time, leaving the two terms of the face rule. Subtract h(0) to obtain the four-holder formula. With the ends live, the [three-stop identities](test_three_stops.py) give q₂+q₃=2p_b(1)−d(1)+h(3)+2d(3). Since h(3)=h(2) and 2S=q₂+q₃−h(0)−2pₐ(0), the second formula follows. In particular the boundary correction

    W₄ − W₆/2 = d(3) − [d(1)+h(0)]/2

can be checked without measuring the middle contact. The tests check both identities on all 729 colour columns with exact dyadic arithmetic and the first price change with the registered solver on every middle inventory. They hold with arbitrary spectators. They concern the indicated equal-charge domain and active order.

## Independent rate on the same links

Equal-colour turns cannot distinguish g from g+π. Calibrate a,b,c separately on this Level 4 guide with fresh, balanced preparations. Select the five-site paths 01234, 12345 and 54321 respectively. Enrol only the second link in each path. Hold the other sites fixed during that comparison. Use the three stock strings 11015, 51011 and 01511 in path order, where 0 is a vacancy and 5 has charge −3 in thirds. Set the oriented fields along the path to the cumulative charges, with all off-path fields and charges zero. The path links are bridges and each string sums to zero charge. Each trial therefore has balanced endpoints. These controls have their own exterior.

Read the change d in squared field on a full exchange, the order flip probability F after one native record, and the complete exchange sign X on a separate copy, including the electric write. The sign measurement requires a supplied interference comparison. All three links give the same results.

| d | F | X |
|---:|---:|---:|
| −3 | .499966446 | −.017682696 |
| 5 | .499906798 | .029467644 |
| 8, held out | .499761431 | .047134520 |

Use the [two-detuning inversion](../row_23/turn_scale.md) with event probability one. For electric coefficient χ and hⱼ=√(1+j²(χ/g)²/4), X=d(χ/g)F and F=sin²(g h_d)/h_d². Assume a common positive rate at most 1700π and a common electric coefficient across the tags. With absolute errors 10⁻⁸ on each input, the first two rows yield .78539814 < g < .78539818 and .00925925 < χ < .00925927. They predict the held row within the propagated intervals. Multiplying both rates by five preserves every equal-colour gate and the ratio X/F but moves F at d=5 by more than .001. This comparison fixes the angular price branch within the stated range. Applying it to the colour preparations uses the registered common rate across species and matching sizes. The exact identities above use the registered g=π/4. The calibration interval checks its scale independently.

## 2b · What remains open

This comparison measures work under a change of active contacts on a fixed guide. It connects the same shared preparation to pressure in link and count units. No change in proper length, clock lapse or transverse area is inferred. A physical strain interpretation still needs an independent geometric measurement of that variation and a test of the work per measured strain. The cycle does not establish a self-powered switch, an energy unit in seconds or a gravitational coupling.

From the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.price_cycle"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_price_cycle"
~~~
