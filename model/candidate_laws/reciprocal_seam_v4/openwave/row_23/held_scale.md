# A local interaction test independent of the age of the launch

**One additional detector setting at 1557806851 and 1557806850 gives the electric to exchange ratio .01178925504.** This one number converts a signed exchange reading into a change of neutral upper occupancy at every subsequent first arrival. It works on both [launch lotteries](transfer_range.md), even where they give opposite signals. Increasing just the last electric coefficient by 25% breaks the comparison.

[Detector calculation](held_scale.py) · [Records](held_scale.json) · [Checks](test_held_scale.py) · [Law](../../SPEC.md#the-local-comparison)

## 2a · Measure the price on occupied links

Repeat the [transfer experiment](transfer_range.md) on the ten holders in the receipt, from 1557806147 to 1557806862, numbered 0 through 9. Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated follow-up. Keep the N preparation, companion test at 9, zero exterior, all waits and writes, exchange 8 held and parked faces. Each holder counts matched continuing records from the pulse at 8, just before A. Repeat with opposite pulses +i and −i on the upper. Count the requested companion jointly with each reading, scoring zero for every miss. Use fresh, equivalent copies for each stop and incompatible question. Launch ages stay hidden.

At a stop both neighbours count how many uppers they share, without recording which one has an upper. When there is exactly one, record the other charge q in thirds and the entering cut e immediately before this pair, zero at the left boundary. Read the sign σ of their full exchange including its write. All these labels commute with the sign. Keep

    Y = σ / d,    d = q(2e+q)

and set Y to zero otherwise. The numerator uses a supplied exchange comparison. The denominator needs no measurement of the ordered cut inside the pair. Here q is 1 or −3 and d is always odd. No division by a rare tag frequency is needed. The receipt also gives the unweighted tagged sign and, on separate copies, the frequency of an upper on the left.

### Why it works

Use the left-upper and right-upper orders as the two alternatives. The cut inside the pair is e or e+q. Up to a common price the generator on this block is

    χ d R − g S,

where R selects the right upper and S exchanges the alternatives. The other terms commute with this comparison during the active visit. Conservation of its mean and of each block's weight therefore gives, with r = χ/g,

    change in mean Y = r × change in right upper frequency.

Both changes vanish on the remaining blocks. The identity holds for arbitrary incoming correlations with spectators and arbitrary mixtures of launch ages. For a linear average of exchange signs that must recover this unit flow on each resolved block, the weight is forced. A sharp incoming order has nonzero transition probability on these blocks. Its sign change is r d times its rightward flow. This reasoning uses the local generator form, including its common g, and leaves common shifts invisible.

At visit B on 7–8, count two, average the +i and −i preparations. The incident tagged sign vanishes because these phases cancel its off-diagonal term and commute through A. The incoming right frequency is the original upper reading at 8. The outgoing right frequency is the new pair count minus the existing near reading at 7. Thus only one additional terminal setting is needed. On colour A the difference is −.00796639234. Dividing the new mean Y by that difference yields r above. The declared g = π/4 would give χ = 1/108. A zero flow would not calibrate this ratio.

One phase-sensitive comparison is necessary if only order probabilities are available and the incident coherence is unknown. On a sharp order, reversing χ leaves every one-visit order probability unchanged, even with arbitrary incident diagonal pulses. The sign change reverses. This minimality statement concerns that local comparison and a signed coefficient. It covers neither calibrated coherent inputs nor later interference experiments.

### Predicting the held upper reports

Let δ denote +i minus −i. At each receiving holder j the earliest crossing occurs on j–(j+1). Before it, the pulse choice at 8 cannot yet affect the upper frequency at j by the [order of visits](transfer_range.md#a-pulse-and-an-independent-range-comparison). The visit preserves the pair's total upper count. Consequently

    δ Pr(upper at j after) = −δ(⟨Y after⟩ − ⟨Y before⟩) / r.

The two sign readings use copies stopped one count apart. The left upper reading is held out. These are local predictions conditional on other records at each distance, with no fit to the 28 held contrasts. They do not predict a remote signal from the near data alone. The calculation uses known preparations explored in the earlier work.

| Receiver | Count | Lower A | Lower B | Colour A | Colour B |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 | 5 | −.006209 | −.006037 | −.177651 | −.183257 |
| 5 | 6 | −.003752 | −.003080 | −.098808 | −.103313 |
| 4 | 7 | −.001339 | −.001363 | −.050031 | −.049250 |
| 3 | 8 | −.000393 | −.000809 | −.030406 | −.031346 |
| 2 | 9 | −.000802 | −.001226 | −.019633 | −.023762 |
| 1 | 10 | −.000446 | −.001128 | −.006720 | −.010926 |
| 0 | 11 | +.000265 | −.000265 | +.001512 | −.001512 |

All computed predictions agree with the held readings within 10⁻⁹. On colour at 7 the denominator is always −3 because holder 9 carries +1. Using −3 everywhere instead reverses both lower predictions at 0.

Increase χ only on the 0–1 contact at count eleven by 25%. The lower A upper contrast barely changes, from .00026465 to .00026485. The sign comparison using the original r now predicts .00033106. Dividing by the new ratio instead restores all four predictions. This is a detector control for a localized change.

Allow absolute error ε = 8×10⁻⁸ per reported mean including rounding, with exact preparations and operations. Calibration error is bounded by η = (1+3r)ε/(.00796−3ε) < .0000105. For a nominal prediction P the two sign differences and division cost at most (4ε+η|P|)/(r−η), plus 2ε for the held contrast. Even twice that combined allowance is below each discrepancy on the altered contact. This is a required precision on simulated probabilities. No sample count or archived detector sensitivity is assumed.

The resolved interaction is the **local price ratio**. The measurements identify it without assuming a stationary incoming line or selecting a launch age. A separation here counts successive visits on the guide. Linking these to calibrated momentum transfers, measuring the effective response after accounting for the intervening material and predicting its onset from an independently identified lightest charged excitation remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.held_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_held_scale"
~~~
