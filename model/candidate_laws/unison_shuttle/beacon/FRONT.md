# Predicting where the departure will matter

## 1 · Which readings change?

On each ordinary neutral L3 settlement use the [single early
transfer](BEACON.md). For each later meter predict what that
meter would read if its field response omitted just this
one transfer. Use the recorded signed movements through the
preceding close, including any later movements of this charge.
Call the resulting forecast $p_i^0$.

The target is an actual measurement $Y_i$ in receiver 0's
sealed copy. Use the squared discrepancy

$$
R_i=(Y_i-p_i^0)^2-3.
$$

This subtraction removes the calibrated detector noise
variance in expectation. A single estimate may be negative.
The large-scale profile uses **no direction or amplitude
from the full predictor** to weight the measurements.
The full forecast, numerical checks and timing alternatives
establish separately how to interpret the residual.
A deficiency shared by both predictors could also contribute
to an excess. No second physical history was observed.

Use aligned local labels, one reference interval $\pi/(6\log 3)$
per active write. At delays 1 through 64 there are 122,880
electric opening means and 164,352 real loop components per
sphere. A report copied to several homes counts once.
[The second delivery](audit_front.py) reads the opposite home
words, computes the omitted forecast independently and
checks the scores from 1279.

## 2a · Predictions frozen before the new run

[Plan](FRONT_PLAN.md) · [Reader](front.py) · [Fits and first
held comparison](front.json) · [Measurement error](POWER.md)
· [Prospective plan](FRESH_PLAN.md) · [New forecast](fresh.py)

Fit only on 717002, 818010 and 919006. Neither 1020040 nor
1130007 contributes a parameter. The first held survey had
been used in earlier work. We retained the fitted parameters
and plans by hash before running 1130007.

For each instrument separately, predict the mean of $R_i$
from delay $h$ and distance $d$ by

$$
p(h,d)=\frac{A}{1+\exp((b+md-T(h))/w)},\qquad
T(h)=h+\eta h^2/128.
$$

The curve reaches half its plateau at $T(h)=b+md$.
This tests a spreading response. The delay includes
sensitivity growth in a nonlinear prediction. It may
exceed the first physical transit time.

* **Time only** uses $d=0$. All instruments of one kind
  are assigned the same profile.
* **Steps** uses the number of corner graph steps from
  the nearer source corner, divided by ten. Each edge
  takes the nearer of its two endpoints.
* **Arc** assumes a unit round screen. It uses the shorter
  angular separation from the source side's normalized
  midpoint. Electric detectors use normalized edge midpoints.
  The loop reports use the actual corner addresses.
* **Chord** gives those same points their straight-line
  distance through a unit ball. The [round geometry](../../unison/round_screen/geometry.py)
  comes from the delivered faces with a supplied embedding
  convention. No independently measured depth enters.

The fixed fits take $\eta=0$. For each location rule fit
a second curve allowing $-0.95\le\eta\le1$. On training
only, combine distances rounded to the nearest 0.005,
using the actual mean distance and count per bin. Minimize
squared error from several initial settings. Score exact
distances on both held surveys. The saved curves are
numerical solutions with no global optimum claim.

| Instrument | Fixed profile | Plateau $A$ | Offset $b$ | Lag slope $m$ | Width $w$ |
|---|---|---:|---:|---:|---:|
| Electric | Time only | 0.250 | 48.33 | 0 | 6.29 |
| Electric | Steps | 0.347 | 23.59 | 28.56 | 2.51 |
| Electric | Arc | 0.348 | 22.45 | 20.88 | 2.89 |
| Electric | Chord | 0.351 | 20.72 | 24.71 | 3.19 |
| Loop | Time only | 0.541 | 48.21 | 0 | 6.58 |
| Loop | Steps | 0.725 | 24.74 | 25.34 | 3.69 |
| Loop | Arc | 0.724 | 24.24 | 18.87 | 3.56 |
| Loop | Chord | 0.720 | 20.49 | 24.26 | 3.41 |

The seven curves give 21 pairwise comparisons per instrument.
Report each mean squared loss against $R$. For a difference
use the [simultaneous noise bound](POWER.md) with 0.01 total
error over 42 comparisons on that survey. This treats the
calculation of $p^0$ as fixed. It does not quantify systematic
errors, the selection of a model family or variation across
new initializations.

## 2b · Which profiles won?

| Settlement | Instrument | Time only | Steps | Arc | Chord | Variable steps | Variable arc | Variable chord |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1020040 | Electric | 19.03287 | 19.02319 | 19.02251 | 19.02208 | 19.02388 | 19.02350 | 19.02357 |
| 1020040 | Loop | 20.25309 | 20.21076 | 20.21081 | 20.21212 | 20.21083 | 20.21082 | 20.21133 |
| 1130007 | Electric | 19.16388 | 19.15285 | 19.15368 | 19.15404 | 19.15259 | 19.15349 | 19.15356 |
| 1130007 | Loop | 20.56154 | 20.51729 | 20.51962 | 20.52077 | 20.51744 | 20.51972 | 20.52016 |

Lower is better. The **six location-dependent curves all beat
time only on loops** on both settlements. On the new sphere
the graph rule reduces mean squared error by 0.04425 with
simultaneous half-width 0.03044, about a 0.22% reduction
relative to time alone. The arc improves on the chord by
0.00115 with half-width 0.00388. The data cannot distinguish
them at this resolution. The signs and intervals appear in
[the new report](fresh.json) and [the earlier report](front.json).

Neither held survey resolves any other pairwise difference on
either meter. Both independent implementations agree on all
84 decisions. The largest absolute difference in reported
loss, loss difference or half-width is below $6\times10^{-11}$.
The [new sphere](FRESH.md) was scored with the exact frozen
coefficients. The earlier curves and new scores have separate
error budgets.

A profile that varies with distance need not imply direct
travel through a ball. Both distances are functions of the
same angular separation, and the time dependence of the
response could reflect the sensitivity of nonlinear dynamics.
The [second emission](AGING.md) tests one way to distinguish
a change of optical scale from a response that evolves after
each transfer.
