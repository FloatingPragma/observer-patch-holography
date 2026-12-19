# Can separate detector clocks make the decisions exact arrivals?

**2a · Recorded decisions.** In the [four 320-home Unison Loom
histories](DELAYS.md), homes 0
and 319 can check two facts using only resolved loop decisions.

1. For each of the twelve detectors there is a question where
   it decides by label **10** and at least seven detectors
   decide at label **24** or later.
2. Every two detectors have a question where both decide
   at label **24** or later.

**2b · Clock consequence.** Even if the opposite detectors are
unknown, their clocks have separate offsets and gains, and the
rates can differ, the proposed fast modular conversion needs
at least **6.73 writes** of error on some reading. This tests
a conversion from decision labels to arrival times. A detector
can need several measurements to recognize a signal. Physical
travel time, proper duration and a moving body's rest frequency
remain open. Loom is a candidate. The final law is open.

[Calculation](delay_horizon.py) · [All pairings](test_delay_horizon.py)
· [Finite comparison in Lean](DelayHorizon.lean) · [Hand fit](METER_HAND.md)
· [Delay reader](DELAY_READER.md) · [Opposite pairs](DELAY_PROOF.md#opposite-pairs)

## The two questions for one detector

Use the [original manifest](manifest.json), LF SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The two recipients match local labels, settings and reports
after delivery. Take the twelve questions of each L2 history
in order 6093, 7093, 8093, 9093. Number the 48 rows from zero.
For detectors 0 through 11 in order, the rows for the first
fact can be

~~~text
24 25 2 39 28 17 18 19 32 33 46 11
~~~

Any partition into six pairs has a whole pair among seven.
For detector i choose the indicated question q and a late
pair j,k there. Detector i and its mate m have a second
question r with both late, by the second fact. The two
questions may be from different preparations. This pooled
test keeps the instrument and pair assignments fixed. The
single-history tests below allow both to change between
preparations. The checks repeat the stopping rule on the
recorded contrasts, verify all 66 choices for the second
fact and enumerate all 10,395 matchings. A wrong decision
counts at its actual label. An undecided detector supplies
neither an early nor a late reading.

## How fast can every clock approach its limit?

Test coordinates \(c_i-H_i(t)\) at each detector i, for
arbitrary constants \(c_i\) and positive decreasing \(H_i\).
Within each question require equal coordinate sums on all
opposite pairs, as in the [delay formula](DELAYS.md).
There is no assumed relation between the two emission times.
The true label of a resolved arrival can differ from its
decision label by at most d in either direction. A missing
decision requires a possible arrival coordinate with positive
H, with no bound taken from its label.

Write \(H_i(q)\) for the value at the corrected arrival.
Subtract the opposite-pair comparisons at q and r. The
offsets drop out and

\[
 H_i(q)+H_m(q)+H_j(r)+H_k(r)
   =H_j(q)+H_k(q)+H_i(r)+H_m(r).
\]

For early and late limits a,b choose i maximizing
\(H_i(a+d)\). The left side is at least this maximum. The
right side is at most four times \(\max_s H_s(b-d)\).
If \(2d<b-a\), the maximum remaining distance to a clock
limit therefore cannot fall by more than a factor four
over this interval. At least one detector has
\(H_s(b-d)/H_s(a+d)\ge1/4\). The [Lean lemmas](DelayHorizon.lean)
check the cancellation and the factor bound.

For \(H_i(t)=A_i\exp(-g_i t)\), allow every \(A_i>0\).
If all \(g_i\ge g_0>0\) then necessarily
\[
 d\ \ge\ \max\{0,(b-a-\log(4)/g_0)/2\}.
\]
The same bound holds when each clock contracts at least
this fast over the indicated interval. It uses no angular
coordinates and imposes no spatial dimension beyond the
paired delay hypothesis. A change of fixed time origins
is included in the independent gains.

**Which rate is supplied?** Test the [modular
identification](MODULAR_CLOCK.md) \(g_i=2\pi\theta_i/\log 3\).
For a common hand rate, the [joint meter test](METER_HAND.md)
permits only \(\theta\ge0.454\) radians per write on the
tested branch under its calibration. For independent rates,
a floor of 0.454 on every detector is an additional
hypothesis. A pooled fit cannot establish that floor on
each instrument. At this floor the fourteen-label gap
requires \(d\ge6.73\). With exact decisions at least
one rate would need \(\theta_i\le0.01732\). Arbitrarily
slow conversions evade this particular bound. The tests
include such a fit on a separate arithmetic example.

## What changes with the instrument?

Each entry gives a certified label gap \(b-a\). Use
only resolved decisions in the window 1 through 44.
The paired column uses the opposite assignment recovered
from the first two loop tables. The unknown column uses
the two facts above with the best common gap for that
test. Reversing the resolved labels by \(45-t\) tests
a growing exponential in place of a decaying one.
A dash means this search gives no positive gap.

| Meter and decision | Paired | Unknown | Reversed, unknown | Unknown within each history |
|---|---:|---:|---:|---|
| Loop threshold | 15 | 14 | 7 | 3, 5, 9, 9 |
| Loop odds | 16 | 16 | 11 | 8, 11, 7, 10 |
| Loop template | 14 | 13 | 4 | 9, 10, 9, 7 |
| Electric threshold | 13 | 6 | 2 | —, —, —, — |
| Electric odds | 13 | 13 | 8 | 7, 5, 8, 12 |
| Electric template | 11 | 8 | — | —, —, —, — |

The template is a calculated detector response with the
measurement errors absent. Its gap shows why the clock
mismatch alone cannot establish a physical propagation
effect. Even on 8093 by itself, the measured primary loop
gap of nine requires at least 4.23 writes of allowance at
the proposed floor. A comparison that independently times
the interval from arrival to recognition could change the
interpretation. The measured decision labels and the
conditional bound would remain the same.

~~~sh
python -B -m model.candidate_laws.unison_loom.delay_horizon
python -B -m pytest -q model/candidate_laws/unison_loom/test_delay_horizon.py
~~~
