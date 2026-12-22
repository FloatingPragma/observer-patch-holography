# Would a local electric signal change a clock?

**The stationary hand readings distinguish the ordinary turn
from a frozen turn on every sphere.** They leave both tested
responses to the previous electric readings unresolved.

[Plan](HAND_PLAN.md) · [All signs and probabilities](hand.json)
· [Predictor at 0](hand.py) · [Replica at 1279](audit_hand.py)
· [Offline checks](test_hand.py)

## 1 · Which clocks could stay at one home?

Use each [settled delivery](README.md) at 0. Take all active
hand reports where the home made at least one strict cancellation
and never exchanged a discrepancy with a single during that
write. Since the preceding reset or preparation there must be
no earlier firing on the interval. Each exchange would have
triggered a report. These 994 intervals therefore need only
local operations for the forecast. No private seal outcomes
enter. This selection cannot put the clock at a tracked
discrepancy on the reporting close. A strict cancellation
leaves a single, and gaining another sign would require the
excluded exchange.

## 2a · Predict the sign before scoring it

Start with the common initial or reset hand. Apply the
[two-frequency turn](../../unison_spindle/law.py) once per
active write, then the three port rotations in the reported
order, driven by the oriented opening differences. Use the
home's own sign measurement. A rate of one corresponds to
$\pi/(6\log 3)$ per write. Hold preparation, port rotations,
choice of measurement, reset and contact history fixed while
multiplying the free frequencies by each candidate rate.
Conditional on these non-hand records the model specifies
independent Bernoulli draws. The second reader reproduces
the probabilities and decisions from the same reports.

For each turn take the mean squared opening average on the
three adjacent edges over up to eight **previous** writes.
Subtract the noise variance 3 and clip at zero, obtaining $U$.
Use $x=U/(3+U)$, initially zero. Slow and fast use $1-x/2$
and $1+x/2$. Uniform uses the mean slow rate over the selected
turns of that history. This last control uses the full design.
Only the two variable rates use a strictly past local exposure.

## 2b · What the clocks resolve

Entries after the count columns are natural log likelihoods of
nominal over the alternative. Above 7.8241 the named alternative
loses. Below −7.8241 nominal loses. This uses the unit expectation
of the likelihood ratio under the denominator model with
$0.01/25$ per directional comparison. The plus counts have exact
two-sided Poisson binomial tails between 0.134 and 0.431 under
nominal, above the separate $0.01/5$ cutoff.

| Start | Signs | Plus / expected | Frozen | Half | Slow | Fast | Uniform |
|---|---:|---:|---:|---:|---:|---:|---:|
| 717002 | 208 | 58 / 67.04 | 31.92 | 9.17 | 0.86 | −0.41 | 0.15 |
| 818010 | 189 | 59 / 52.81 | 47.97 | 14.50 | 0.69 | 0.54 | 0.53 |
| 919006 | 193 | 48 / 55.00 | 46.04 | 13.14 | −0.46 | 1.20 | 0.36 |
| 1020040 | 192 | 52 / 59.80 | 40.79 | 14.61 | 0.17 | 0.42 | 0.76 |
| 1130007 | 212 | 66 / 61.09 | 28.80 | 4.17 | 0.08 | −0.08 | −0.39 |

Assuming alignment of active labels, only 3 reports on 1020040
and 17 on 1130007 occur during any of the reference excursions.
No selected sign is at 0. Thus this is a test of local clock
response on other reporters in the delivery. The electric
proxy has no established relation to gravitational potential.
A calibrated comparison of a moving clock with a stationary
one on the same route remains open.
