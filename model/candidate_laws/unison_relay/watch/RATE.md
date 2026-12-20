# Can a transported hand separate elapsed turns from a phase shift?

Home 5's final detector resolves the sign of the added cut through a
change in relative phase. The rate of the hand's internal rotation
remains compatible with **one nominal turn per write at all three
polarities**. Allowing an unknown initial angle at each polarity, the
change even in the polarity is between −0.009512 and +0.010987 nominal
turns per write. Fixing the first turn narrows that interval to
−0.000778 through +0.001212.

[Plan](PLAN.md) · [Delivered records](receipts.json) ·
[Reader](ratio.py) · [All bounds](ratio.json) · [Lean identities](Rate.lean) ·
[Controls](test_ratio.py)

## 1 · Calibration and comparison

The 432 complete L0 settlements are the same ones used for the
[two-setting phase prediction](PHASE.md). Here we use all four
preparations. This is a different inference on the same measurements.
For each polarity $q=-1,0,1$ and final write $T=5,6,7$, the hand
originally at 11 travels through 10 and 15 to home 5. Check the
[recorded route](phase_math.py), including the transfer at the
meeting. No active detector resets this hand before its terminal
sign. The other hand ends at 15. Only 5's detector is scanned.

For each chosen initial doublet phase $j\pi/2$, [the acquisition
and bracket reader](runs.py) use twelve fresh settlements, changing
the uniform input to this detector at the midpoint of the remaining
interval. The delivered positive or negative sign sets one endpoint.
This measures the transition threshold to $2^{-12}$ under a controlled
input, assuming a repeatable instrument and the same operations up to
that read. An ordinary single sign has no such precision. The
reference clock advances $\pi/(6\ln 3)$ per active origin write.

## 2a · Eliminate the unknown phase before reading a rate

The full port rotations act as identity. Starting with identity links,
central gains and loop kicks preserve a scalar action on each block.
For the [supplied free rotation](../../unison_spindle/law.py) the
triplet projected back on its initial axis has amplitude

$$
A=a+b e^{-ix},\qquad a=(5-\sqrt5)/10,\quad b=1-a,\quad ab=1/5 .
$$

Here $x$ is the accumulated angle of the rotating triplet component
relative to its fixed component. The [odd detector](../../unison_weave/law.py)
gives the four positive probabilities

$$
P_j=\tfrac14 |A-i e^{i(v+j\pi/2)}|^2 .
$$

The relative phase $v$ may change arbitrarily with $q$ and $T$.
For a given $q,T$ it must be common to the four preparations. The
controlled phase must leave the apparatus and path fixed. The formula
also requires equal block weights, the calibrated analyser and unit
coherence. Under these assumptions,

$$
c_T=5(P_0+P_2)-4=5(P_1+P_3)-4=\cos x_T .
$$

The preparation indices 0 and 2 differ by $\pi$. The two opposed
probability sums cancel the interference separately. Define
$z=(P_0-P_2)+i(P_3-P_1)$. Then

$$
z=-i\overline A e^{iv},\qquad |z|^2=(3+2c_T)/5,\qquad
i z A=|A|^2 e^{iv}.
$$

All nine pairs of sums overlap and all nine squared contrasts agree
with their required amplitudes within the measured intervals. These
are necessary checks. Forcing every threshold to one half would
pass the sum comparison and fail the squared contrast.

### What three dwells identify

At each polarity assume a constant angular increment $w=r\pi/6$
on writes 2 through $T$, with $0\le r\le2$. An arbitrary initial
triplet angle common to the three dwells drops out because

$$
 c_5+c_7=2c_6\cos w,\qquad c_5-c_7=2\sin x_6\,\sin w.
$$

The middle cosine stays near −1. The first identity gives $r$ on
the specified monotone branch. The second gives $x_6$ modulo $2\pi$
because the first bound separates $\sin w$ from zero. With one
dwell the aliases matter. At the ideal five-write reading both
$r=1$ and $r=1.5$ fit even when the first turn is fixed. At seven
writes $r=2/3$ also fits the ideal reading. With independent unknown
triplet angles at every dwell there is no such rate inference.

The first data column uses the 0 and $\pi$ settings alone. The
second intersects both opposed sums with the physical cosine range.
Both allow an unknown initial angle separately at each polarity.
The last fixes $x_T=[1+(T-1)r]\pi/6$ and checks every branch in
$[0,2]$ against the combined cosines. All displayed limits round out.

| Cut $q$ | Opposed pair | Four settings, free start | Four settings, fixed start |
| --- | --- | --- | --- |
| −1 | [0.990314, 1.007795] | [0.990314, 1.003045] | [0.999725, 1.000504] |
| 0 | [0.992048, 1.009476] | [0.992048, 1.003038] | [0.999245, 1.000504] |
| +1 | [0.992048, 1.009476] | [0.996737, 1.003025] | [0.999725, 1.000412] |
| $(r_++r_-)/2-r_0$ | [−0.018294, 0.016588] | [−0.009512, 0.010987] | [−0.000778, 0.001212] |

The last row averages **rates** after inversion. Opposite link phases
can give an even change in the raw probabilities at unchanged rate.
An analytic test of the reader with an imposed even change of −0.061
and an unknown starting angle recovers that change and excludes zero.
This control tests the inference only.

### Recover the remaining phase

$\arg(i z A)$ estimates $v$ modulo $2\pi$. If the initial turn is
fixed and both blocks share the measured rate with frequency ratio
$\rho=(3+\sqrt5)/2$, add $\rho x_T$ to get the residual phase.
Subtract the neutral residual at the same dwell. No central potential
or sign of the expected shift enters this inversion.

| Final write | −1 minus neutral, rad | +1 minus neutral, rad |
| --- | --- | --- |
| 5 | [1.10076, 1.12251] | [−1.12098, −1.10070] |
| 6 | [1.37646, 1.40200] | [−1.40075, −1.37644] |
| 7 | [1.65252, 1.68282] | [−1.68060, −1.65093] |

Each pair contains the [predicted shifts](PHASE.md)
$-5q(T-1)/18$. The sum of the two shifts is compatible with zero
modulo $2\pi$. The neutral residual itself is around −0.037 radians.
Subtracting it matters. This comparison has used all four settings.
The independent choice of which settings to withhold belongs to
[the other reader](phase_test.py).

### Errors and identification limits

The reader expands each dyadic probability bracket by $10^{-9}$ on
each side for the ideal full-turn approximation. This is an explicit
tolerance assumption. A probability error of at most $\eta$ contributes
at most $10\eta$ to a single opposed-pair cosine. The calculations use
128-bit Arb enclosures. For a fixed start, split the whole rate interval
into dyadic cells and discard a cell only if some predicted cosine
interval is disjoint from the measured one. Retain and merge surviving
cells at width $2^{-21}$. The [JSON](ratio.json) lists every surviving
component. The results are outer bounds. Interval overlap alone cannot
guarantee that every point in those bounds is realizable.

With unknown $v$ the interference cannot by itself measure the
doublet frequency. A change in doublet advance can be absorbed into
an equal change in link phase. Unknown windings of $x$ would also
change the correction $\rho x$ by a nonintegral number of turns.
The opposed sums identify a triplet rate. Reading it as a common
rate requires the shared rotation model. A systematic change inside
the triplet, a different projection, or an unnoticed reset could
change the inferred angle. The preceding bounds do not cover those
changes of instrument.

## 2b · What this leaves open

The measurements constrain rotations **per active write** of an
identified hand. Converting a rate difference into a proper-duration
difference needs a calibrated frequency per proper time, shared start
and end comparisons, and evidence that the clock keeps that calibration
on both routes. A source-induced lapse between stations can coexist
with unchanged rotations per local write. The [two-way timing
test](../belt/LATE_PROOF.md) has separate assumptions on signal
propagation. Neither the physical placement of these stations nor the
source's total stress follows from the hand.
