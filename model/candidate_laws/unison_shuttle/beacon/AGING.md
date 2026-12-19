# Is the change in delay shared by successive emissions?

**The two continued clocks make worse predictions on all
five histories.** The data favour a response timed from
each departure over these particular extrapolations of a
changing optical scale. They leave other expansion histories
open.

[Plan](AGING_PLAN.md) · [Second emissions](aging.json) ·
[Reader](aging.py) · [Checks](test_aging.py)

## 1 · A comparison after calibration

The initial [loop profiles](FRONT.md) admit both fixed and
variable optical timing. In particular the fitted quadratic
coefficients are negative for all three distance measures.
For a signal at label 2 one cannot distinguish a change
in the conversion of time for every signal from the same
conversion applied to time since each departure.

For each survey, take the first odd move last at both homes
from label 34 on, breaking ties by lowest edge address.
Every selected move is at 34. Use only the loop readings
at labels 67 through 98. All are beyond the final training
label 66. The first four archives were familiar from other
tests. The second-source plan was specified during the
1130007 execution, before seeing its scores. It is separate
from the test frozen before that execution.

## 2a · Does the new source matter?

Home 0 has the common survey at its seal. Use first opening
differences, signed gains through each preceding close and
the two numerical implementations as in [the original
comparison](BEACON.md). The second calculation reads 1279's
copy. Each comparison takes 82,176 real loop readings.
The last column gives the score against omitting the one
transfer, in detector errors, for the native calculation.

| Start | Homes | Pair of loads | Omitted score |
|---|---|---|---:|
| 717002 | 232, 516 | 12 → 21 | 97.00 |
| 818010 | 464, 1120 | 10 → 01 | 94.53 |
| 919006 | 1258, 1261 | 12 → 21 | 97.93 |
| 1020040 | 1092, 1136 | 21 → 12 | 98.54 |
| 1130007 | 984, 1008 | 12 → 21 | 97.84 |

The numerical gap is below 0.00547 for every pair of
predictions in detector error units. The full predictions
pass the power and projection checks on both implementations.
The omission is rejected in each case, with 0.01 error
allocated across 30 checks. This tests the importance of
one drive to a nonlinear conditional response. It does not
measure the size of a physical force.

## 2b · Predicting the second profile without refitting

Use one active reference write of $\pi/(6\log3)$ per
time unit at each origin. Assume equal rates and aligned
labels for this comparison. Take the original emission at
2 as an optical calibration reference. For a new departure
at $s=34$ and a delay $h$, compare the following.

* Fixed rate gives $h$.
* Time since emission gives $h+\eta h^2/128$.
* Continuing the first clock gives
  $h+\eta(h^2+64h)/128$.

The third follows by subtraction at the two labels on
$T(t)=t+\eta(t-2)^2/128$. It predicts less optical time
at the same delay. Use the fixed loop parameters on
[all seven original profiles](front.json) and two continued
ones. The steps and arc continuations remain increasing.
The chord continuation would run backwards near the end,
so it has no such test.

Here is the reduction in mean squared error from using
time since emission instead of continuing the first clock.
Both choices keep the **same** fitted coefficient and
spatial profile. Intervals use the [measurement bound](POWER.md)
with 0.01 error across all 180 comparisons.

| Start | Steps, reduction ± bound | Arc, reduction ± bound |
|---|---:|---:|
| 717002 | 0.16089 ± 0.09289 | 0.15967 ± 0.08953 |
| 818010 | 0.12890 ± 0.08926 | 0.12654 ± 0.08867 |
| 919006 | 0.15899 ± 0.09359 | 0.16190 ± 0.08966 |
| 1020040 | 0.16984 ± 0.09364 | 0.17072 ± 0.08979 |
| 1130007 | 0.16734 ± 0.09360 | 0.16836 ± 0.08976 |

All six spatial profiles using fixed rate or time since
emission beat both continuations on all five surveys. The
six remain mutually indistinguishable at this precision.
Thus a negative coefficient in a one-emission fit is
insufficient evidence for expansion. The result assumes
fixed station geometry, a shared alignment and the stated
instrument response. It does not require resetting the
observer's own clock at each transfer.
