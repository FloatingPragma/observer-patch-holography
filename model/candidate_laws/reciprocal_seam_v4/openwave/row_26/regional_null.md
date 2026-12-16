# Two changes missed by the entropy slopes of all holder subsets

On the [exterior-matched guide](crossing_bit.md), **every simultaneous holder entropy has zero first derivative in two independent directions**. Yet the two ordinary *distributions* of active exchange price distinguish both. The mean prices agree. This tests which record an entropy-to-source identification uses.

[Calculation](regional_null.py) · [Exact table](regional_null.json) · [Independent checks](test_regional_null.py)

## 2a · The same blank, at both cuts

Use entry 1235 on Level 202 r13952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [six holders in order](../row_23/neutral_balance.md) are 1370901816, 1370901768, 1370899716, 1370899719, 1370899718, 1370899724. These are simulated follow-ups with supplied preparation, alignment and sign analysers. On fresh copies stop before B=(23,45) or one continuing write later before A=(12,34,56), waits included. All answers count.

The shared blank is I/20 on three neutral uppers and three vacancies. Use the four steady Hermitian changes leaving the exterior 1,2,5,6 fixed at both cuts. Set both local odd changes b,c to zero, hence the [entire action profile](profile_area.md) is unchanged. The remaining plane has basis

* U, the [binary complement](shared_source.md) denoted R in the calculation.
* V₀, the primitive Gaussian-integer change orthogonal to U, signed to increase the double odd rate at B. Its squared Hilbert–Schmidt norm is 16320.

The [pair comparison](pair_probe.md) uses N=−U/√20 and V=V₀/√16320 with this sign convention. Write the change as u V₀ + v U. For example, take either sign of V₀, U or V₀−2U divided by 4096. Their norms are below 1/20 after division, so both signs are admissible.

## 1 · What is invisible?

The calculation checks both cuts on the entire plane. The full word diagonal is zero for a change. On any holder subset the blank eigenvalue of a word is its number of completions divided by 20. Thus its negative log is diagonal on support, with **zero** change of expectation. This is the von Neumann entropy derivative at the blank. It holds for all 62 nonempty proper subsets, adjacent or otherwise. The family of slopes has rank exactly two on the four matched directions. Pair equalities on 13 and 23 are independent there, and each pair slope is its equality change times ln(3/2).

Even arbitrary measurements on up to three simultaneous holders give identical probabilities. The tests trace every complement explicitly. Thus every sum of such local operators has unchanged mean, including the first action derivative for independent variations of neutral exchange exposures over any number of unobserved visits. Each derivative inserts one active odd projector transported back to release, and the comparison is steady. This argument excludes no multitime correlation or change of interaction outside that class.

U vanishes on tracing out **any** site. So no collection of separate measurements confined to proper subsets at one cut per copy can recover both changes. V₀ survives on 2345. Its reduced entropy can change at higher order.

## 2a · Read the active price instead

Resolve the commuting active signs, keeping only the number of odd answers. Each odd adds π/2 to the active exchange price in radians per count. The constant electric price cancels. Columns are ordered by count from zero.

| Cut | Blank counts out of 20 | Change per u | Change per v |
|---|---|---|---|
| B | 10, 8, 2 | 20, −40, 20 | 0, 0, 0 |
| A | 7, 9, 3, 1 | 2, −26, 46, −22 | 1, −3, 3, −1 |

Let x be the change of B's double odd probability and y that of A's triple odd. Then u=x/20 and v=−y−11x/10. **Hold out the one-odd rate at A. Its change must be 2x+3y.** Errors ε per probability difference cost at most 6ε in the comparison including the held value. The two histograms together have rank four on the matched differences. Their means alone determine b and c, and the inversion above applies after subtracting those components.

Score each answer by minus the log of its blank probability. On the hidden plane the Shannon entropy slopes of these actual count records are

    B    x ln(16/5)
    A   −(x+y) ln(27/7).

The V₀−2U control gives zero at A even as its histogram changes. No nonzero linear combination of the two slopes can depend only on the local action profile, even after adding any of the holder entropy slopes above. Resolving price fluctuations and forgetting the individual links changes the entropy comparison. It supplies no physical area, missing gravitational source or clock scale.

Run from RER with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.regional_null"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_regional_null"
~~~

## Can moving the patch recover the shape prediction?

**Every nonzero equal-size shift has opposite signs on F and the spread arm R.** This holds for any two subsets and either cut. In units of the common contrast C, remove the positive log factor below. For size two the equality changes (F,R) are (8,−5/2) on 13 and (2,−1) on 23. Negate on 14 and 24 respectively, reflect all four in the midpoint, and set all others to zero. The tests verify these identities on the matched space at both cuts.

For size three the least-completed words have all three letters equal. Their indicator is half the sum of the three pair equalities minus one half. For size four the least-completed words leave two identical letters outside. The log factors for sizes two through four are ln(3/2), ln 3 and ln 2. Other sizes have constant scores. Thus size four repeats the pair list, and size three gives zero and ±(5,−7/4), ±(3,−3/4). Sort each list by F. All successive slopes are −1/2 or −1/4. Hence for any increase X on F the shift Y on R satisfies

    −X/2 ≤ Y ≤ −X/4.

This excludes the [inward shifts](profile_area.md) Y=X/2 and Y=X, and no nonzero single subset obeys 0≤F≤2R for a common positive source weighting. It assumes one actual holder subset per aperture. Averaging scores with supplied weights escapes it. From a zero panel to a mixture of 13 and 24 with weights t and 1−t gives (10t−2, 1−7t/2), meeting the two targets at t=4/17 and 2/9 respectively. Neither lottery establishes a physical ball.
