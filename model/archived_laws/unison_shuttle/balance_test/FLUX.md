# Did the electric readings change while the hands waited?

**Yes, in aggregate, even with no intervening local transfer.**
On each history both the opening and loop reports resolve a
change on the combined sample of [matched waits](README.md).
The signs allow the nominal clock rate throughout.

[Plan](FLUX_PLAN.md) · [Measurements](flux.json) · [Reader](flux.py)
· [Independent audit](audit_flux.py) · [Controls](test_flux.py)

## 1 · Keep two measurements out of the forecast

Use only the initial opening differences, geometry and preceding
reported transfers to reconstruct the central component $E$ at
each opening with the calibrated [link update](../../unison_loom/connection.py).
For every wait from first opening $f$ to exchange, let
$v_{er}=E_{er}-E_{ef}$ on each incident edge at each opening
$r$, including the opening before the exchange. Retain every
occurrence of a repeated edge. Before that last opening no load
changed on any of these contacts. The [central balance](../../unison_loom/BALANCE.md)
then predicts the same change from the loop impulses.

Weight two measurements by $v$. The first measures $Y_r-Y_f$,
where $Y$ averages the two opening readings on an edge. The
second measures $-\sum_{k=f}^{r-1}BZ_k$, where $B$ converts
corner reports to the oriented edge kick and $Z$ combines
the two imaginary reports with weights $2/5,-3/5$.
Both weighted sums have predicted mean $Q=\sum v^2$.

Condition on the non-target inputs, opening differences,
closing noise and contact history. Under independent Gaussian
draws the opening mean error has variance 3 and is independent
of the difference. The loop error has variance $39/25$. The
[law](../law.py) uses the loop gradient before detector noise
and orders the contacts using earlier closes. Neither test meter
sets the order. The statistical argument assumes these error
laws. Reproducible pseudorandom draws alone cannot prove them.

## 2a · What the meters say

Add all coefficients at the same detector and label before
squaring. With total weights $w$, the standard error is
$\sigma\|w\|$. Use two-sided Gaussian intervals with 1% shared
across two meters, four groups and six histories. If the lower
distance from the interval to zero is $L$, Cauchy–Schwarz gives
$L^2/Q$ as a lower bound on the sum of squared true mean
changes with the same repetitions. No energy unit is implied.

| L3 start | Combined $Q$ | Opening sum / error | Loop sum / error |
|---|---:|---:|---:|
| 717002 | 4970.6 | 17.38 | 18.98 |
| 818010 | 4514.6 | 16.34 | 18.37 |
| 919006 | 4920.7 | 15.93 | 14.53 |
| 1020040 | 4812.8 | 14.46 | 16.66 |
| 1130007 | 4815.1 | 17.34 | 17.24 |
| 1240030 | 4479.2 | 15.61 | 17.12 |

All 48 intervals include the forecast. All 24 loop comparisons
and 13 opening comparisons exclude zero. The [audit](audit_flux.py)
uses the other orientation of the cumulative sum for loops.
With the full releases it also sums the opening differences
directly on receiver 1279. All 24 opening estimates agree with
receiver 0 within $6.4\times10^{-12}$. Both copies count once.

## 2b · Can this change explain the sign of a clock shift?

At each turn let $m$ be the mean of $v^2$ over its three
edges and set $U=m/(1+m)$. Repeat the [clock comparison](README.md)
at $g=1,1/2,1/4,-1/2,-1$. With a separate log threshold of
$\log 24000$ for both directions of these 120 comparisons, the
nominal rate beats both signs of the half and full multipliers
on every combined sample, and the positive quarter on three.
Neither sign of charge alone resolves any multiplier. All six
continuous covers retain zero. Aggregate agreement of the
meters does not identify the source at each individual turn.
A rate change common to the hand and its reference could escape
this comparison.
