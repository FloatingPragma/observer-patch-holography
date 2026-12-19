# Can the magnetic response set the clock rate?

**The direct conversion fails on both levels.** At fixed spatial
scale, assigning a duration of $\sqrt K$ reference turns per
write from the mean central stiffness conflicts with the measured
hands. So does assigning $K$ turns. A common multiplier remains
possible with the noisy loop readings alone. If the stiffness is
also required to equal its forecast from the recorded openings
and transfers, the L2 pool challenges **every multiplier between
zero and three** in both conversions. The L3 pool alone leaves
some multipliers open.

[Reader](hands.py) · [Measurements and scores](hands.json) ·
[Checks](test_hands.py) · [Launch selection](PLAN.md)

## 1 · Which hands and which reports?

Use the unchanged unpulsed law on [the same complete
settlements](../outside_survey/REPLAY.md). Homes 0 and 319
on 176 L2 histories and 0 and 1279 on four L3 histories
compare deliveries. They match reports by originating home and
active label. No private seal, seed or scheduler duration
enters the forecasts. A pooled score tests one proposal across
preparations. Each observer has its own history.

Use every active label $t$ from 2 through 24 or the earlier
stop. Select a hand read at that label exactly one free turn
after its preceding reset. Trace its origin by the exchanges
in the transaction reports. The origin can differ from the
destination. Keep every eligible sign including hands that
stayed home. The selection and coefficients use no hand
answer. Compare these overlapping groups separately.

* **All** includes every such sign. **Crossed** requires at
  least one exchange that write.
* **Destination** or **source** requires that address to have
  participated in an odd entering pair at the last appointment
  of both homes at $t-1$, regardless of the allocation.
* **Selected** uses the destination and exactly the
  [disjoint launches](impulse.py) also used for the impulse
  comparison. The launch label begins at 2, so these answers
  begin at 3. These are the same endpoints on the following
  write. A measured hand there need not have come from its
  launch partner.

An age-one selection conditions on the actual paths and triggers.
It gives no unconditional motion probability. Neither a sample
of sign times nor a change in hand address measures elapsed time
between appointments.

## 2a · Two measurements at the same label

For each label take the arithmetic mean of the real loop
readings over the $m$ distinct corners, once each. In the
[central direction](SECTOR.md) this gives

$$
 \widehat K=\frac1m\sum_j
 \left(\frac{2}{15}\Re R_{3,j}+\frac3{10}\Re R_{2,j}\right),
 \qquad \sigma=\sqrt{97/(300m)}.
$$

The real components have independent error variance three in
the supplied Gaussian instrument. The trace bound gives
$-1\le K\le1$ for the conditional mean. Intersect that range
with $\widehat K\pm 4.854366\sigma$, using the exact quantile
in the [reader](hands.py). This spends 0.005 over at most
$180\times23$ two-sided comparisons. A strictly nonpositive
upper endpoint would independently challenge a positive clock
assignment at that write. Every interval here lies above zero.

| Level | Measured means | Range of measured means | Half-width | Range of forecasts | Largest absolute standardized residual |
|---|---:|---:|---:|---:|---:|
| L2 | 3,987 | 0.321–0.863 | 0.217 | 0.441–0.775 | 4.167 |
| L3 | 92 | 0.469–0.753 | 0.109 | 0.500–0.727 | 2.455 |

The last two columns concern a separate, stronger calibration.
Use the opening differences on the first write, the earlier
recorded gains and the [full nonlinear link step](../../unison_loom/connection.py)
to predict the two real traces at label $t$. Apply the same
average to them to obtain $K_*$. This prediction receives no
real loop readings. The sums of squared standardized residuals
are 4,007.73 on L2 and 93.04 on L3. Agreement within measurement
error permits the calibration. It does not measure $K$ to
the numerical precision of the calculation.

For each selected sign rebuild the amplitude of the reset hand
in its two moving components and its fixed component. Use all
three recorded opening contrasts at the appropriate homes,
the complete transported links, and the parity detector at
the actual destination. The [Spindle free turn](../law.py)
gives the plus probability

$$
 p(u)=|a+b e^{-i\theta u}+d e^{-i\rho\theta u}|^2,\qquad
 \theta=\pi/6,\quad \rho=(3+\sqrt5)/2.
$$

Here $u=1$ is one active turn of $\pi/(6\log 3)$ modular
units at the reference calibration. The proposed change acts
on the whole free turn, holding the paths, detector basis, link
and contact settings fixed. It makes no assignment of time
within a write. Real trace errors and sign sampling errors are
independent under the supplied instrument.

## How to test every duration inside an interval

For a positive multiplier $c$, test $u=c\sqrt K$ and $u=cK$.
Allow every $K$ in each simultaneous interval and every $c$
in a tested bin. Bound each probability on that time interval
using 16 equal subintervals. For the stronger calibration take
$K_*\pm10^{-7}$ and two subintervals on the finer multiplier
grid. For coefficients $a_i$ and frequencies $\omega_i$, a
bound on $|p''|$ is

$$
 M=2\sum_{i<j}|a_i a_j|(\omega_i-\omega_j)^2.
$$

Enlarge the extrema of the grid values by $M h^2/8+10^{-7}$
on both sides for step $h$, using the linear interpolation
error. The numerical allowances are empirical. Clip the
result to $[0,1]$ and project the reference probability
$p=p(1)$ into this interval to get $q$. The reference itself
is clipped to $[10^{-12},1-10^{-12}]$ for arithmetic.

Score the observed answer by $\log(p/q)$ for plus or
$\log((1-p)/(1-q))$ for minus. Under any admitted plus
probability $r$, the expected likelihood factor is

$$
 1+\frac{(r-q)(p-q)}{q(1-q)}\le1.
$$

This includes zero evidence when the interval contains the
reference. It even permits each answer a different duration
inside the same range. Conditional independence of the signs
given settings and trigger histories bounds the product
expectation by one. The test requires the same sign sampling
and noise calibration under each rival. No likelihood is
optimized on the observed sign values.

The exploratory cutoff is $\log(3440/0.005)=13.442$ rounded up,
covering 200 histories or pools, five groups and two conversions,
plus 360 multiplier bins in each conversion on each pool.
Together with the loop allowance the total is 0.01 within this
family. The archive has been examined before. The selected
subset and the stronger calibration are follow-ups. In
[hands.json](hands.json) the four numbers per score give the
number with nonzero weight, observed log gain, expected log gain
and variance under the reference signs.

## What the receivers can distinguish

The direct test uses $c=1$ and the noisy meter intervals.
Entries following the sign counts give log gains for the
reference clock.

| Panel | L2 signs | L2 square root | L2 linear | L3 signs | L3 square root | L3 linear |
|---|---:|---:|---:|---:|---:|---:|
| All | 106,546 | 198.19 | 735.50 | 9,381 | 54.90 | 166.15 |
| Crossed | 102,411 | 190.66 | 705.02 | 9,006 | 53.59 | 160.82 |
| Destination | 15,016 | 17.80 | 81.24 | 1,289 | 0.47 | 10.67 |
| Source | 26,733 | 35.92 | 174.17 | 2,376 | 9.10 | 36.28 |
| Selected | 9,973 | 7.76 | 45.35 | 852 | 1.65 | 9.30 |

For all signs at L2 the expected gains are $240.91\pm21.83$
and $802.64\pm39.66$ at one standard deviation. At L3 they are
$49.50\pm9.93$ and $155.89\pm17.58$. On their own L3-1804
and L3-41004 challenge the square root at 16.24 and 26.10.
All four L3 histories and L2-730099 challenge the linear choice.
The selected launch endpoints alone challenge only the linear
choice on pooled L2. In particular their smaller sample leaves
the square root open.

## 2b · Can a common scale rescue the conversion?

These are outer ranges left by the all-sign comparison on
$0\le c\le3$. Each bin covers a continuum of scales. Survival
of a bin does not establish a fit.

| Source of stiffness | Bin width | L2 square root | L2 linear | L3 square root | L3 linear |
|---|---:|---|---|---|---|
| Measured intervals | 0.05 | 1.05–1.55 | 1.30–2.10 | 1.10–1.65 | 1.35–2.25 |
| Conditional forecast | 0.01 | none | none | 1.21–1.45 | 1.66–1.75 or 1.76–1.82 |

The smallest L2 gains under the stronger calibration are
32.13 for the square root and 179.41 for the linear choice.
That result assumes that the same calibrated mean predicted by
the link dynamics sets the duration. It is stronger than the
exclusion available from the measured precision alone.

**Physical scope.** The square root conversion assumes fixed
distances and that a change of optical speed in label units is
entirely a change of lapse. This identification requires a
physical derivation. In a description where optical speed
depends on the ratio of lapse to spatial scale, taking lapse
$N=1$ and a varying spatial scale leaves every reference hand
probability unchanged. So does a medium affecting only optical
propagation. The signs alone select neither one. The arithmetic
mean is a proposed common stiffness. No result here establishes
a local characteristic speed, physical area, expansion, or
gravity.

## Repeat

Use the [pinned archive arguments](../reunion_stock/REPLAY.md)
from the repository root. The first command replaces the
derived report. Tests use the checkout alone.

~~~sh
python -m model.candidate_laws.unison_spindle.optical_response.hands "$DATA" "$RUN" "$L3"
python -m pytest -q model/candidate_laws/unison_spindle/optical_response/test_hands.py
~~~

On L2-826093 the [independent checks](test_hands.py) trace
origins through the full clock polynomial, compare the three
coefficients, and recompute the real means with opposite
endpoint words, a separate force calculation and a series
exponential. They also check the probability envelopes and
expected factors at both endpoints of a test interval.
