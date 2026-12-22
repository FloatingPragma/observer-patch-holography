# Can every write supply only outgoing energy?

**A scan of all 27,661 intervals resolves no negative interval
after correction.** A follow-up on the same histories gives
evidence for negative transfer work when the nonlinear
description predicts it. The comparison across starts clears
the exploratory 1% threshold. It misses the corrected five-error
threshold and loses its significance without L2-246191.

This tests an extra condition on the [radiation proposal](../recoil/PLAN.md).
Suppose the measured transfer work on each active write equals
newly emitted positive energy on that write, with no inflow,
absorption, storage or separate work term. Every interval must
then have nonnegative work, whatever mass scale or motion
determines the amount.

[Scan plan](PLAN.md) · [Scan](read.py) · [Results](read.json)
· [Follow-up plan](FOLLOWUP.md) · [Predictions](model.py)
· [Follow-up results](model.json) · [Checks](test_prices.py)

## 1 · Which records?

Use the same twelve unmodified quiet L2 settlements as the
[loss comparison](../balance/README.md). Homes 0 and 319
verify the same transferred records. Sum contacts by their
origin's active labels, one reference modular interval
$\pi/(6\log 3)$ each. Alignment across homes and a stationary
physical reading are assumptions. Both [prices](../../unison_loom/ACTION.md#work-and-stability)
are assigned costs in the action units. Neither is a direct
reading of radiation escaping through a distant surface.

## 2a · Can one interval rule out an outgoing price?

For each start sum joint estimates over every contiguous
nonempty interval. The variance is the sum of the corresponding
covariance block, including the off-diagonal entries. The
strongest negative standardized result at both prices occurs
at **write 22 of L2-246191**, where one pair disappears.

| Instrument | Transfer first | Midpoint |
|---|---:|---:|
| Joint | −1.74 ± 0.47 | −1.66 ± 0.41 |
| Opening | −4.98 ± 1.38 | −3.08 ± 0.98 |
| Loop | −1.71 ± 2.40 | −1.89 ± 2.41 |

These are one conditional standard error each. The two joint
deficits are 3.73 and 4.02 errors. Even with just the two
original methods the 1% cutoff for the scan is 5.22 errors
after allowing both prices, every interval and both methods.
The separate instrument readings on the selected interval
share data with the selection.

**Independent selection control.** Split the joint readings
into two independent, noisier estimates. Pick labels on one
where both estimates of work are negative. On the other, test
the two prices and the upper comparison below. In each
direction the weights are proportional to the smaller
predicted deficit divided by the sum of the two variances.
Neither direction clears the cutoff. The smallest adjusted
probability under the [original plan](PLAN.md) is 0.374.

For this split, let $K$ be the joint covariance of the two
write series stacked together. For each price use its temporal
weights from the [balance method](../balance/README.md) on the
same electric covariance. Stack both maps before multiplying
by their transpose to retain the cross terms. At each label
take the divergence of the electrical reading less accumulated
gains at homes 0 and 319. Divide each by three. The disjoint
three-contact incidences give independent standard Gaussian
errors $e$ under the instrument model. Gauss balance leaves
no signal in these differences. The incidences annihilate the
loop subspace, so these errors are independent of the joint
estimate $X$. Then $X\pm K^{1/2}e$ have covariance $2K$
each and zero cross covariance. This uses the actual meters.
No fresh random errors or histories are generated.

## 2a · Does a prediction identify a deficit?

After seeing the scan, use the first 24 labels of every
history. The [conditional reader](../relay/loops.py) uses
the delivered initial contrasts and actual gains to predict
each cost. Use no opening averages or loop reports to select
the labels. Both predictions are negative on 23 of 288 labels
across ten histories. The second field implementation and
a one-spacing shift of each initial contrast keep that set and
change no predicted cost by more than $10^{-12}$ in this run.

For each selected write use the smaller predicted deficit
divided by the sum of the joint variances as its weight. The
table gives external weighted **sums**. The weights total
17.5134. The joint estimator uses both instruments.

| Source | Transfer first | Midpoint | Weighted sum of larger reading per label |
|---|---:|---:|---:|
| Conditional prediction | −13.77 | −11.96 | −11.57 |
| Opening | −30.49 ± 7.24 | −22.05 ± 5.07 | −18.45 |
| Loop | −10.49 ± 11.36 | −9.50 ± 11.45 | −8.12 |
| Joint | −14.23 ± 2.55 | −12.05 ± 2.27 | −11.40 |

The meter errors are independent of the conditional predictor
under the [Gaussian calibration](../cycles/METHOD.md). The
opening estimates clear 1% for both fixed prices. The loop
estimates have insufficient precision. The predictions use
the same balance law as the joint estimate, so this comparison
cannot validate that law independently.

**Allow a different mixture on every label.** Let $w_i\ge0$
be the fixed weights and $X_{ip}$ the measured costs at prices
$p$. If there is an admissible nonnegative convex mixture
on every label, one true endpoint on each must be nonnegative.
Choose such an endpoint $p_i$ using the true means alone.
Its measured weighted sum has nonnegative expectation under
this hypothesis and is Gaussian. The reported statistic
$U=\sum_i w_i\max_p X_{ip}$ dominates that sum. Its negative
tail is therefore bounded by the Gaussian lower tail using

$$
s^2=\sum_{ij} w_i w_j\max_{p,q} K_{ip,jq}
$$

as a variance bound for the chosen sum. The bound applies for
any such choices. It is not a standard error for $U$ itself.

The joint result gives $U=-11.40$, $s=2.55$ and a deficit
of 4.46 errors. The adjusted one-sided probability bound is
0.00153. The follow-up allows for three methods, three
instruments, three statistics and fourteen panels by multiplying
each tail by 378. Omitting L2-246191 gives $-5.28$ with bound
1.91 and deficit 2.77, below the 1% cutoff of 4.04. No single
start establishes this upper comparison at that cutoff.
The two original methods retain their original adjustments
in [read.json](read.json). Allowing three methods instead
increases those bounds by half, capped at one.

## 2b · Interpretation

The result challenges identifying each signed transfer cost
with positive outward radiation. A negative transfer could
instead involve exchange with existing fields. A measurement
of outgoing radiation would have to identify the delayed flux
and close the full energy balance. The original scan and
follow-up share records. The adjusted bounds cover the named
comparisons only. New independent starts would test whether
the conditional selection generalizes.

## Replay

The [manifest](../quiet/sample/manifest.json) has SHA-256
`29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b`.
The commands replace both reports and check every interval
directly, the two-price covariance against an independent
electrical solve, and the variance bound against every
assignment on the selected labels of each start.

~~~sh
python -m model.candidate_laws.unison_shuttle.outgoing.read
python -m model.candidate_laws.unison_shuttle.outgoing.model
python -m pytest -q model/candidate_laws/unison_shuttle/outgoing
~~~
