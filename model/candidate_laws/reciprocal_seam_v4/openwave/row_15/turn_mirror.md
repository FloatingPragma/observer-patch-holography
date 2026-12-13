# Could the extra turns come just from opposite reflection signs?

**Crossings between opposite signs cannot explain a price below the isolated pair.** A low joined price requires two sweep phases to coincide a whole turn apart **within one sign** during the calibrated ramp. To price every private input of [packet C](../row_13/filtered_split.md) below the pair requires such a crossing **within each sign**. The sign probabilities can be tested at the registered visits. They leave open whether these crossings occur.

[Comparison](turn_mirror.py) · [Binary frequencies](turn_mirror.json) · [Integer checks](test_turn_mirror.py) · [Price convention and overall bound](turn_threshold.md)

## Which reversal can the holders test?

Use the twelve holders from 1557806156 to 1557806862 with the [same uniform neutral order, exterior and four-count clock](turn_threshold.md). These are simulated follow-ups on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

At the chosen stop apply the [calendar correction](../transfer/calendar.md) W, including its electric phases and contact prefix. In that frame R reverses the twelve labels, negates and reverses all eleven cuts, and reverses the six ordered colour ranks with their signed action. Ask for its plus sign by coherent comparison with a bypass, erasing any record of the arm. This terminal detector and its phase calibration are supplied. Setup and readout time are separate from the free clock.

Compare release with count four on fresh copies. For C column 4, numbered from one, the plus probability is .815098 at both stops. Omitting W gives .775810 and .751698. The bare reversal uses the wrong contact order. The corrected equality persists at every whole sweep.

On C use the [36 input probes](../row_13/escape.md#how-36-binary-frequencies-suffice). The signed probabilities satisfy these bounds on all mixtures and superpositions **within** the indicated triples.

| Private columns | Sign | Probability above |
|---|---|---:|
| 1, 3, 4 | + | .800 |
| 2, 5, 6 | − | .840 |

The test checks positive leading minors of the reconstructed restrictions after allowing 16 millionths of operator error from one millionth of total error per binary frequency. The triples were selected after inspecting the calculation. They refer to the six calibrated modes, with no identification of charged species.

## Why both signs constrain the continued prices

Use the [common duration multiplier](fragment_flow.md#the-extra-premise) d from zero to one. The exact calendar argument applies at every d by scaling **both** electric and exchange terms. W(d) conjugates the native sweep to V(d) with even then odd links, and W(0) = I. Reflection sends link j to 10−j, keeping both layers and the squared cuts. Hence each layer and electric drift commutes with R. This proves the repeat prediction at d = 1.

Any continuous Hermitian price J(d) starting at zero also preserves these two spaces after conjugation by W(d). Indeed one can continue real analytic eigenphases on the interval, using local logarithm cuts and analytic diagonalization on each sign separately. Choose the turns continuously from zero. This yields an analytic log on the direct sum. For uniqueness use the [whole-turn argument](../rest_reference/additive_clock.md#why-a-joint-crossing-cannot-change-the-sum). Away from isolated nonzero whole-turn differences this log is scalar on every sweep eigenspace. Any other continuous log commutes with it there, hence everywhere, and their difference has continuous integer-turn eigenvalues starting at zero. Opposite-sign coincidences cannot exchange turns.

Write n = 69,300, H for the sum of the four incident generators, and μ for the [whole-sector mean](turn_threshold.md). Each sign has determinant phase linear in d since V is a product of exponentials preserving it. Its derivative at zero uses H because the calendar equals the identity there. Thus at d = 1

    mean J± = (n μ ± tr(RH)) / (n ± tr R),
    |mean V±| ≤ (n × .018 + |tr(RV)|) / (n ± tr R).

The following finite counts use the 13,860 words of six positive, two lower and four neutral seats.

* Only 60 palindromes contribute to tr R. The [signed colour character](residual.md#how-the-trace-is-evaluated) of reversal is 3, so tr R = 180. A single unequal adjacent swap cannot take a word to its reverse. It would need to swap the central pair, incompatible with all multiplicities even. Thus only palindromes contribute to tr(RH) too.
* Their squared cuts sum to 1,680. Across their 660 links the sum of traces of reversal times swap is 120. Unequal charges give zero, identical lower or neutral labels give 3, and adjacent colour ranks give −1, −1, 1, −1, −1 in order. Consequently tr(RH) = 3 × 1680/27 + (π/4)(3 × 660 − 120).
* In tr(RV), after the even layer the even cuts must already have their final reversed values, while the odd cuts retain their initial values. This determines the intermediate word. Exactly 496 words allow the required pair orders on both layers. Each contributes modulus at most five by unitarity, so |tr(RV)| ≤ 2,480.

The [same sine inequality](turn_threshold.md#what-does-the-source-action-require) now gives, for the maximum in each sign,

    b± − 2π ≥ mean J± − 3π/2 − √(1 + π²/4) |mean V±| > 5.227.

A mean below the [attainable isolated price](fragment_flow.md) of 3.473363 requires a price below 3.474 within some sign. That sign alone must therefore span more than 8.036 radians at full duration. Along the ramp its width starts at zero and must pass through 2π, a same-sign coincidence.

Finally suppose **every** input on C has mean below 3.474. Each sign's projector onto prices below 4.343 for plus or 4.136 for minus must have rank at least three. Otherwise some vector in its indicated triple misses that projector entirely. Nonnegativity of the continued prices and the measured sign weight give a mean above at least .800 × 4.343 or .840 × 4.136, both exceeding 3.474. Thus each sign requires a width above a whole turn. This stronger requirement uses the entire private family. No coincidence is observed by the sign test alone, and this calibration supplies no absolute mass.

## How many branches would have to meet?

In each sign set B = 4.343 + 2π and F(t) = t − (π/2)(1 − cos t) + sin t. The same trace estimate gives

    mean F(B − J) ≤ B − mean J − π/2 + √(1 + π²/4) |mean V| < −.884.

For J ≤ B the sine inequality gives F(B − J) ≥ 0. The largest squared-cut sum is 244. The [phase-slope bound](turn_threshold.md#what-does-the-source-action-require) therefore gives J ≤ 244/27 + 11π/2 < 26.32, counting all four electric intervals and eleven exchanges. Hence F(B − J) > B − 26.32 − π − 1 > −20 everywhere. More than .884/20 of the branches in each sign exceed B at the endpoint.

If every C input beats 3.474, each of the three required low branches in a sign ends more than a whole turn below every such high branch. All start at zero.

| Sign | Dimension | High branches at least | Branch pairs meeting a whole turn apart at least |
|---|---:|---:|---:|
| + | 34,740 | 1,536 | 4,608 |
| − | 34,560 | 1,528 | 4,584 |

These lower bounds count pairs of continued branches with multiplicity. Many pairs can meet at the same ramp parameter. The counts give no probability of a crossing or weight of a prepared packet.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.turn_mirror"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_turn_mirror"
~~~
