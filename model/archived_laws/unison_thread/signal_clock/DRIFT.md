# Can a pair of local clocks account for the travel discrepancy?

**2a · 2b. Two clock readings in the same active record.**
Exact reciprocal flight requires a **one-tick** difference between
two elapsed intervals. The signs on 80 controlled L3 spheres put
the difference in **[−0.5672, 0.6397] ticks** at 99.9% conditional
coverage. If these calibrations carry over, at least one of eight
directed timings misses its assigned reciprocal duration by at
least **0.0450375 tick**. The calibration across preparations is
an assumption. The comparison cannot establish physical curvature.

[Protocol](DRIFT_PLAN.md) · [Runner](drift_run.py) · [Seals](drift_view/manifest.json)
· [Measured signs and predictions](drift.json) · [Independent check](test_drift.py)
· [Timing bound](LATENCY_PLAN.md) · [Intervals](latency.json) · [Lean](RelativeDrift.lean)

## What the two stations test

The [twelve measured delays](TETRA.md) come from four changes of
preparation at A, B, C and D. Suppose each direction uses a fixed
travel time shared with the reverse direction. Use $X_i$ for the
proposed time of local label $i$ at station $X$. Subtract the
reciprocity comparisons with C from the comparisons with A. The
required equality is

$$
 (D_{188}-D_{17})-(B_{188}-B_{17})=A_{16}-A_{15}.
$$

Take the right side as one time unit. The nominal reference
interval is $\pi/(6\log 3)$ per local write. For the 171 increments
on labels 18 through 188, let the total elapsed times in reference
units be $171+b$ and $171+d$ at B and D. To test $d-b=1$ experimentally
we make three **additional calibration assumptions**.

1. Each local duration multiplies the free hand rotation at the
   specified home. The incident port interactions retain their
   measured settings. The reference unit is the same at A, B and D.
2. Durations outside the selected interval have ordinary length.
   Within the interval any positive increments are allowed. The
   total shifts are within one unit of nominal at each station.
3. The same two totals apply to every calibration and carry over
   to the earlier travel experiment. The detailed distribution
   across the writes may vary.

A clock that changes its totals when the preparation changes
escapes this test. No external master clock is compared with a
home's proper time. The earlier first responses are ideal
contrasts between separate histories. An individual observer
has yet to resolve those arrival labels on its own.

## 1 · What actually reached the two observers

On each of 80 new L3 settlements, hold a signed load at 1038
(B) and at 1215 (D). Give each an opposite reserve two contacts
away. Use all four sign combinations equally. The [preparation](station_run.py)
conditions a load draw and offer comparisons. It also narrows the
opening differences at the two detectors. The pair averages,
ballots, contact ordering, intervening field responses and final
sign draws still come from Thread. These very small pulses are
exceptional settings. They are supplied to calibrate the instrument.

Send from 1035 through 1033 on 191 and from 1206 through 1212
on 192. Whether the middle home has already met its detector
determines whether cancellation occurs on the same write or the
next. [The reader](drift.py) verifies the two contact words at
each meeting on both routes, the offer comparisons, the holds
and the cancellation. Neither detector exchanges hands or
reads early. The two signs are active records on **one** sphere.
The two holders and homes 0 and 1279 verify the same complete
active history at their respective seals. Comparisons between
the 80 different preparations are laboratory statistics.

All 80 settled. There were 15,393 active writes across the starts.
47 ended on label 192 and 33 on 193. Home 0 sealed at 240 or 241,
1038 at 237 or 238, and both 1215 and 1279 at 236 or 237.

| Detector | Active read | Trials | Positive signs |
|---|---:|---:|---:|
| 1038 | 191 | 49 | 21 |
| 1038 | 192 | 31 | 28 |
| 1215 | 192 | 47 | 39 |
| 1215 | 193 | 33 | 9 |

The ordinary forecast at 1038 gives 48.36 positives with conditional
standard deviation 3.90. We read 49. At 1215 it gives 50.12 with
standard deviation 3.79. We read 48. The sign pairs in order
$--,-+,+-,++$ occurred 10, 21, 22 and 27 times respectively.

## 2a · How to compare arbitrary rates with the detector

The [unrestricted pulses](STATION.md) gave a weak comparison of
two specific rates. On one [ordinary history](RETIME.md) a family
of variable rates can even preserve all sign probabilities exactly.
Here every measured port angle at either detector has magnitude
at most $1.001\times10^{-7}$. For an ideal pulse with generator
norm one the operator norm of its difference from identity is at
most the magnitude of that angle. Telescope the unitary products.
For a binary reading the probability change is bounded by the
resulting vector difference, by applying the reflection $2P-I$.
The total error at a read on $n$ is at most
$3n\cdot1.001\times10^{-7}$. This holds for **any** sequence
of the intervening free turns.

Retain every measured pulse in the ordinary forecast. For a
bound on the other forecasts remove them analytically with the
error above. In this comparison the free rotations commute. Set
$R=(3+\sqrt5)/2$, $w=1/(1+R)$, $\theta=\pi/6$. The prepared
triplet has weight $w$ on the zero frequency axis. Its other
component has frequency one and the doublet has frequency $R$.
The [parity detector](../../unison_weave/law.py) gives

$$
 p(u)=\tfrac14|w+(1-w)e^{-i\theta u}+c e^{-iR\theta u}|^2
$$

at elapsed $u=n+b$ or $n+d$, with $c=1$ at 1038 and $c=-i$ at
1215. The probability derivative has absolute value at most
$2\theta R<3$. Only the likelihood bound uses the no-pulse
calculation. No simulator turn or record is replaced.

## 2b · What the timing hypotheses predict

For each trial use both signs, conditional on the opening
settings, comparisons and read locations. Hand draws are
independent in the calibrated detector model. Their outcomes
never feed the contacts or future pulse choices. Do not condition
on commitments containing the signs. Scan $-1\le b\le0$ with
$d=b+1$ in cells of width $10^{-4}$. Enlarge the probability
of the observed outcome by the pulse budget, $0.00015$ for
the half-cell and $10^{-8}$ numerical slack. Compare the
largest product of these upper bounds with the ordinary
likelihood padded downwards.

The resulting natural log likelihood ratio in favour of the
ordinary turn is at least **18.044** against the full split of
one tick, above the registered $\log(1000)$. The most permissive
cell has $b$ between −0.4575 and −0.4574. Letting B lose the whole
tick gives a lower log ratio of 45.38. Letting D gain the whole
tick gives 37.69. These endpoints help explain why the joint
test matters. Each station by itself permits a split in which its
own duration is unchanged.

Using the no-pulse formula with a conservative budget for **both**
forecasts, the [interval calculation](latency.py) still gives a
lower log ratio above 18.016. This checks the result independently
of the numerical propagation of the ordinary hand.

### Timing error if the two totals can vary independently

The [additional calculation](latency.py) covers the entire square
$[-1,1]^2$ with 400 million cell pairs. It checks the pulse band
from the exact binary readings and uses 112-bit ball arithmetic
for both the ordinary lower and alternative upper likelihoods.
The log ratios are rounded down in units of $10^{-8}$ per sign.
For each B cell, sort the D bounds and retain every allowed
partner, including equality. [Independent tests](test_latency.py)
check the resulting extrema along the diagonals of the square.

Retain cells whose upper likelihood reaches the conservative
ordinary likelihood divided by 1,000. At the true fixed pair,
the expected ordinary-to-true likelihood ratio is at most one.
Markov's inequality bounds the chance of excluding that pair by
0.001 under the stated detector and sampling assumptions. The
coverage concerns the fixed totals. It does not account for
model selection across the project.

The outer set retains 56,939,104 cell pairs. Every retained
$d-b$ lies between −0.5672 and 0.6397. The experiment resolves
the discrepancy without determining the exact elapsed times.

For the implication let $\epsilon$ bound the difference of
each directed duration from its assigned reciprocal value on
A–B, A–D, C–B and C–D. The difference in the two directions of
one pair then has magnitude at most $2\epsilon$. Subtracting
the four comparisons cancels all fixed distances and offsets.
For an upper limit $U$ on $d-b$, [Lean](RelativeDrift.lean) checks

$$
 \epsilon \ \ge\ \frac{A_{16}-A_{15}-U}{8}.
$$

The result constrains one account of travel and clock readings.
Variable latency, movement of the source, preparation-dependent
rates and different transfer paths can all change that account.
It supplies no gravitational source, unique distance or expansion
rate. A geometric claim needs an operational signal with calibrated
delay and a prediction for an independent probe or clock.

## Replay

From the repository root in the [Thread environment](../REPLAY.md),

~~~sh
p=model.candidate_laws.unison_thread.signal_clock
d=model/candidate_laws/unison_thread/signal_clock
python -m "$p.drift" | cmp - "$d/drift.json"
python -m "$p.latency" | cmp - "$d/latency.json"
python -m pytest -q "$d/test_drift.py" "$d/test_latency.py"
(cd Lean && lake env lean "../$d/RelativeDrift.lean")
~~~

The compact windows contain the three addresses on each route
through the last active write and the other endpoint's word.
Other homes and the entire seal computation can be verified by
regenerating the settlements with the [pinned Collider](REPLAY.md).
Every run uses a second legal execution with all arrays compared.

~~~sh
w=$(mktemp -d)
python -m "$p.drift_run" ../large-defect-collider "$w/drift"
diff -qr "$d/drift_view" "$w/drift"
~~~
