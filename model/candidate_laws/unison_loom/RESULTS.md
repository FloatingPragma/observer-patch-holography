# Which later readings require the remembered turn?

**2a · Observer measurements.** [Plan](PLAN.md) · [Decoder](READER.md)
· [Scores](score.json) · [Supplementary measurements](comparison.json)
· [Tests](test_loom_score.py)

Use the same [delivered records](manifest.json) as [the direct electric
comparison](BALANCE.md). Conditional on the opening contrasts and
transactions through the current write, predict separate measurements.
The two receivers can do this retrospectively after settlement. No
sign values, electric averages, closing readings, loop readings, seeds
or private matrices enter the [forecast](score.py). The trigger mask
is computed independently from the transactions and checked. It is
permissible to condition on the contrasts here because they cancel the
electric mean. A law in which that cancellation fails needs a fresh test.

## The reserved level

Use writes 1 through 24 in all four 320-home settlements. On level 1
retain every available write up to 24. The longer trajectories are
sensitive to [numerical precision](ACTION.md). No trajectory was stopped
early. There was no training or per-run parameter fit. A holdout here
means a withheld outcome in a generated history of the specified process.
It provides a check of distinguishability and implementation.

| Alternative to the specified response | Loop gain | Closing gain | Hand sign gain | Sign Brier loss of alternative |
|---|---:|---:|---:|---:|
| No force from either adjacent loop | 25,132.7 | 7,161.0 | 908.5 | 0.19341 |
| No impulse from transfers | 6,442.1 | 4,143.2 | 501.6 | 0.17229 |
| Identity for every initial link | 12,086.8 | 4,136.9 | 904.0 | 0.19484 |
| Exchange hands without the link turn | 0 | 0 | 1,044.9 | 0.20535 |
| Only the central component of the force | 9,755.5 | 4,879.1 | 617.0 | 0.17815 |
| Full prediction | 0 | 0 | 0 | **0.14512** |

Gains are full log score minus alternative log score in nats.
The final control on the force is supplementary. Counts are 62,208
individual trace coordinates, 46,080 closing values and 5,272 signs.
The full mean squared residuals in units of detector variance are
1.007 and 1.014 on the two continuous channels. The hand loss
is the mean square error of the probability of plus. Log scores
use a probability floor of \(10^{-15}\) which never bound on this panel.
Without L2-6093 the sign gains in table order remain 677, 407, 703,
801 and 484 nats. The closures and loops alone cannot test carriage.

For independent Gaussian observations with variance \(1/s\), let \(d\)
be the difference of predictions. The gain has mean
\(G=s\|d\|^2/2\) and standard deviation \(\sqrt{2G}\) under the
full conditional mean. The JSON gives [observed, expected] for
each contrast. No independence across alternative models is assumed.

## A signal across a neighbouring loop

Keep a ring only after at least two updates, with **zero previous
transfers on every one of its boundary seams**. Opposite transfers
would disqualify the ring even if they cancel. Fix the opening turns.
The candidate with all transfer impulses deleted then differs on this
ring only through an adjacent loop in an earlier update. With both loop
forces disabled the deletion has exactly zero effect. This follows by
induction on the untouched boundary and is tested independently.

| L2 settlement | Ring observations | Gain for keeping the source | Expected |
|---|---:|---:|---:|
| 6093 | 89 | 12.44 | 13.82 |
| 7093 | 121 | 18.39 | 13.66 |
| 8093 | 135 | 12.18 | 13.53 |
| 9093 | 207 | 44.01 | 49.24 |
| Total | 552 | **87.03** | **90.25** |

These are 2,208 coordinates **within** the loop sample. The conditional
standard deviation is 13.44 nats. Without the longest run the gain is
74.59. The 51 L1 ring observations give only 0.46 nats. This identifies
an indirect dependence on off-boundary transfers among these models.
A travel time, speed or unique propagation law would require more evidence.

## Which gauge readings do the reports support?

The [gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1201)
names three loop contrasts. Write \(a,b\) for the three- and two-block
traces of a loop. Unitarity gives \(b=\det_2(W)\,\bar b\) and the
total determinant is one. Hence
\[
 |b|^2(1-\mathrm{Re}\det_3 W)=2(\mathrm{Im}\,b)^2.
\]
This formula holds even at zero trace, where the weighted reading
has no sensitivity. Dividing noisy reports by a noisy magnitude would
bias the inference. Subtract \(1/s=3\) from each squared real reading
before combining. The resulting [direct readings](comparison.py) on
15,552 L2 loops are in trace units.

| Quantity | Recorded mean ± model SE | Predicted |
|---|---:|---:|
| \(9-\lvert a\rvert^2\) | 3.881 ± 0.079 | 4.006 |
| \(4-\lvert b\rvert^2\) | 2.133 ± 0.062 | 2.053 |
| \(2(\mathrm{Im}\,b)^2\) | 1.098 ± 0.081 | 1.212 |

Variances use \(2/s^2+4\mu^2/s\) for each squared coordinate of
mean \(\mu\). The summaries overlap. Omitting the longest run gives
3.838 ± 0.091 against 4.032 and 1.019 ± 0.093 against 1.211 for
the first and third, deviations just over two standard errors.
The [constant magnitude test](READER.md) separately challenges
arbitrary pure rephasings. Large turns and continuing transfers
do not supply the quiet small-turn regime or the linked three-region
correlations of the paper's direction-counting corollary. The data
give no count of eight, three and one propagating species.

## Which direction of influence is missing?

Given the first turns, appointments and transfer history, the field
recursion uses no hand outcomes. All later turn magnitudes can also
be changed at fixed comparator winners without affecting its means.
A script could replace every hand while leaving every electric and loop
report unchanged at fixed detector draws. In particular the equality
of the two field scores for bare swaps is structural.

For a falsifiable example add a hypothetical central circulation per
previous hand sign around the first listed corner of its home, using
the same ring orientations. This preserves every Gauss comparison.
Let \(A\) sum these signed ring boundaries on each subsequent write,
\(R=c-o-f+Bz\) be the observed [balance residual](BALANCE.md) in
column convention, and regress \(R\) on \(A\) through zero. The slope
is \(\langle A,R\rangle/\|A\|^2\). Its conditional standard error is
\[
 \frac{\sqrt{(2\|A\|^2+(13/25)\|B^T A\|^2)/s}}{\|A\|^2}
\]
with sums across writes. The [supplementary check](comparison.py)
uses all L2 writes with a predecessor. It gives **0.0139 ± 0.0105**
or **0.0115 ± 0.0127** without the longest run, consistent with zero.
Adding one such unit to the closing detector raises the estimate by
exactly one in the sensitivity test. This checks one proposed response.
A more general experiment would randomize a hand preparation at fixed
transfers and measure a later circulation. Loom predicts no shift.

The full action, opening, detector and reset are choices of construction.
The same conditional distributions admit a classical sampler. All the
tests here concern simulated measurements.
