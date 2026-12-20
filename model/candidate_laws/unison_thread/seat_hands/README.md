# Which hand arrives when two equal loads meet?

**The later signs distinguish two routings on each ordinary
sphere.** Exchanging the hands at every meeting of two
vacancies or two doubles predicts a different sign pattern
and loses on both histories. The same records leave the
placement of one free turn within a moving write unresolved.

[Plan](PLAN.md) · [All scores](results.json) · [Reader](read.py)
· [Inputs](../seat_clock/packet.py) · [Checks](test_hands.py)

## 1 · From the opening to the first actual sign

Use the complete L3 [first launch study](../seat_wave/LAUNCH.md)
and [repeat](../seat_wave/STAY.md). Receivers 0 and 1279
agree on all active reports at seal. Read receiver 0's copy
with the numerical cutoffs from those comparisons. No
additional preparation or detector is used. Each origin
counts $\pi/(6\ln 3)$ per active interval on its reference
clock. No extra free turn occurs at a transfer.

Follow every initial vacancy and double from its recorded
appointments and both endpoint words. An odd split with a
move exchanges hands. Opposite loads cancel without an
exchange. Keep following each released hand as a single
through the remaining contacts to the changed final single
where [Thread](../law.py) reads its first sign. Each release
is identified by that detector home and its active label.
Leave censored hands without a score.

| Start | Through label | Released | Censored | Read away from cancellation | Earlier isolated opportunities on released paths | Distinct releases with such an opportunity |
|---|---:|---:|---:|---:|---:|---:|
| 1963001 | 65 | 346 | 37 | 25 | 177 | 40 |
| 1973001 | 63 | 306 | 56 | 18 | 118 | 26 |

Only four releases on each start both had such an opportunity
and avoided all like encounters. An [isolated opportunity](../first_move/README.md)
can include a miss. Repeated opportunities on one lineage
yield only one terminal sign. These are comparisons of many
origins delivered to 0. They supply no live access to other
homes' meters during repair.

## 2a · What could the observer distinguish?

The reader uses measured offer differences, orders and load
words through each report, withholding every hand answer.
It assumes the [registered preparation and analyser](../../unison_weave/law.py),
oriented ports, [two free frequencies](../../unison_spindle/law.py)
and [link update](../../unison_loom/connection.py).
Apply a free turn before the contacts of each write, one
port pulse for every encounter and the appropriate link
or its adjoint on each exchange. The positive probability at
detector j is $|v_0+\eta_j v_3|^2/2$ for the predicted response
column v, with $\eta_j=1$ at an even home and $-i$ at an
odd home.

**Exchange.** Keep every measured appointment and pulse.
Whenever two equal non-single loads meet, compare the ordinary
routing with exchanging their two hands just after their local
pulses, using the current oriented link. Match the two
predictions at the same detector and label. The exchange
changes the predicted opening origin on 112 of 128 affected
releases on 1963001 and 105 of 118 on 1973001. On every
ordinary path without such a meeting the two predictions
agree within $10^{-10}$.

For example, on 1963001 detector 46 reads minus on label 1.
Ordinary routing takes the hand from opening vacancy 41
there, predicting plus with probability 0.199. The alternative
takes the hand from vacancy 34 there, predicting 0.760.
The one minus leaves both possible. It is the pattern across
many signs that distinguishes the forecasts.

**Split turn.** Use all releases with transport of a live
load on at least two distinct earlier writes. On each such
moving write place half the free turn before the contacts
and half after. Keep stationary writes and the entire release
write unchanged. A split of the doublet phase alone changes
no probability within $10^{-10}$ because it commutes with
all intermediate gates. The full split also moves part of
the triplet rotation. The applied angles add to the same total.

| Start | Alternative | Plus / signs | Ordinary expected plus | Alternative expected plus | Log ratio for ordinary | Expected log ratio |
|---|---|---:|---:|---:|---:|---:|
| 1963001 | Exchange | 26 / 128 | 27.23 | 28.23 | 32.26 | 30.59 |
| 1973001 | Exchange | 28 / 118 | 29.49 | 27.52 | 26.21 | 28.12 |
| 1963001 | Split turn | 26 / 149 | 27.28 | 28.05 | 0.62 | 0.81 |
| 1973001 | Split turn | 29 / 123 | 28.67 | 27.38 | 2.16 | 0.53 |

The split comparison on the 48 moving releases without like
encounters on each start gives 0.18 and 1.35 log units.
These descriptive subsets share the same observations.
The small expected separation limits this clock test.

### Calculation and uncertainty

The [first reader](layers.py) advances every hand through
layers of disjoint appointments using a series exponential.
The [second](walk.py) walks each opening hand separately,
using the other endpoint to read each link gain and a
block eigenvalue calculation for the drift. Maximum probability
differences are below $7.8\times10^{-11}$ on both starts.

For the observed answer use the predicted probability or
its complement. Sum the natural log ratios of these chances
with $10^{-7}$ subtracted from the numerator and added to
the denominator. The expected columns use the unpadded
Bernoulli probabilities. The numerical allowance is a
calibration assumption. Conditional on the measured settings,
the law uses independent detector draws which do not steer
the settings. Under a specified denominator the unpadded
likelihood ratio has expectation at most one. The padded
ratio is conservative if the allowance holds. At $\log(800)$
the eight directed comparisons have total nominal error at
most 0.01. The histories were previously studied. This
allowance covers the comparisons in this plan alone.

## 2b · What remains ambiguous?

Exchanging a transported response is a specific change with
observable consequences. Renaming two otherwise identical
loads while leaving the hands in place preserves all
these detector probabilities. The comparison leaves
individual identity through a like meeting open. There
is no continuous sequence of readings of that charged
hand. The timing test assumes calibrated interaction
operators and measures no independent elapsed proper
time, distance, mass or gravity. Both alternatives are
calculations on the actual records. Neither was run as
a replacement repair law.

## Reproduce

From the repository root use the [Thread environment](../REPLAY.md).
The first command pair reads the two archived prefixes. To
reconstruct the prefixes from initialization with complete
receipt checks, run the remaining commands on the original
numerical platform. The reader checks the exact archive digests.
Derived probabilities on another platform need the numerical
comparison above.

~~~sh
p=model.candidate_laws.unison_thread
d=model/candidate_laws/unison_thread/seat_hands
python -m "$p.seat_hands.read" | cmp - "$d/results.json"
python -m pytest -q "$d"
w=$(mktemp -d)
python -m "$p.seat_clock.packet" "$w"
python -m "$p.seat_hands.read" "$w" | cmp - "$d/results.json"
~~~
