# Could ordinary hopping fit the five-cell readings?

**A single nearest-neighbour band misses at least one of the five frequencies on each background.** This exploratory comparison reuses the [signed phase and return readings](waves.json) of the [five-cell experiment](README.md#the-comparison) at 0, ±.05 and ±.1 radians per cell. The maximum absolute discrepancy in radians per sweep obeys the following bounds, independently at both two and four local counts.

| Field f | Any scalar nearest-neighbour fit | Massive wave using the neutral ruler |
|---|---:|---:|
| −1 | >.002896 | <.000013 |
| 0 | >.000446 | <.0000021 |

The tested alternative is ω(k)=|A+B cos k+C sin k|. Translation-invariant scalar hopping to the next cell and its Hermitian reverse gives this signed first harmonic before the absolute value. Allow an arbitrary offset, direction-dependent phase and overall scale per field, even chosen after seeing all the readings. A shift of the carrier by π just reverses B and C. The comparison concerns the decoded half-splitting on its short branch. It excludes neither a multicomponent walk nor more distant hopping or additional frequency aliases.

## A check that allows unequal errors at opposite pitches

First suppose the signed fit stays positive. Write W(q) for the mean of the two measured frequencies at ±q. For exact pitches the sine term cancels. Every such fit must give

    W(.05) = (1−r) W(0) + r W(.1),    r = sin²(.025)/sin²(.05).

The observed middle value exceeds this prediction. To allow the measured pitches to vary independently, [the test](test_hopping.py) takes ±10⁻⁹ per raw probability. It decodes k from the sine fringe on the positive cosine branch, and ω from each time triple separately. It uses the whole resulting intervals, without imposing symmetry on the actual angles.

For nodes i,j,h near −.1, 0, .1 in any order, define

    Lᵢ(x) = sin((x−j)/2) sin((x−h)/2) / [sin((i−j)/2) sin((i−h)/2)].

This is a first harmonic with constant term, equal to one at i and zero at the other nodes. These three functions interpolate every signed fit. Averaging the weights over the two middle angles gives three positive coefficients summing to one. Thus if every fitted frequency is within E, the middle mean must agree with this weighted prediction within 2E. Interval arithmetic gives the lower bounds above.

An absolute value might hide a reversal. Fix the sign at the central node by overall sign symmetry. For each of the other 15 sign assignments, at least one middle reading differs from the signed interpolation by more than .01 times (1+Σ|Lᵢ|), forcing E>.01. The last column uses the same frequency intervals against √(ω(0)²+c²k²) with the independent upper transfer c². These are sensitivity bounds on simulations, conditional on the guide and branch calibration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_hopping" "$m.test_waves"
~~~
