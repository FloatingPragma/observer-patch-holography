# How to test the clock from the recorded answers

[Results](README.md) · [Free likelihoods](analysis.json) · [Other clocks](alternative.json) · [Guided likelihoods](guided.json)

## What the reader can know

A [trial](release.py) is stored as the starting sign at 0, a list
through first cancellation and the further questions until both
endpoints have answered again. Each question stores the kind, index,
setting, ready mask, outcome, prices in half units before and after
the comparison and any work answers followed by phase tags. Kind
and outcome indices use [the shared table](../calorimeter/flight.py).
Read the mask from its low bit in actor order. Pair endpoints and
face participants are in increasing home order.

The recipient can compare the records after settlement. The checker
verifies consent, a stable final field and dissemination of all home
lists through the graph within the flooding bound. It uses a compact
event archive and a reachability check. It measures no delivery delay.
The archive lists a total order for replay. Only the order at a holder
and the shared event that changes holders enter the timing calculation.

The [reader](carrier.py) starts at home 0. An approved odd contact
with work and phase answers moves the sign to its partner. An approved
odd contact without those answers turns the hand in place. In either
case use the endpoint, port and setting at that contact. A refusal or
a lack of reserve produces no turn. Count the holder’s own ready
answer even when there is no turn. The last contact is a strict
comparison at 0–1. Call the group of its phase tag at receiver 1
$j$, taking tags 0 or 3 as $j=0$, tag 1 as $j=1$, and tag 2 as $j=2$.

The free panel uses seed components `[202612220057, i]` for
$i=0,\ldots,6143$. Even trial indices start a double at 0. The
independent guided panel uses `[202612220103, i, k]` through
$i=2047$. Stream 0 draws the delay and final setting. Stream 1
draws all answers and follow-up offers. It never rejects an
unsuccessful attempt. In the free panel the first strict contact
occurs almost surely by the [short return argument](PAYMENT.md#why-the-calibration-needs-a-second-placement).
In the guided panel each requested move is affordable, each wait has
a positive chance of ending on the next attempt, and the intervening
face is stable. A million-question guard would fail the run if reached.

## Likelihood of one history

Let $v=(1,0,0)$ initially in the three lower levels. Divide out
common factors independent of the hypothesized phase. For incoming
price $Q$ in whole units and inverse price $b=1/16$, multiply by

$$
R=\operatorname{diag}(e^{-b/2},e^{-i\omega},e^{-i\omega})
\quad\text{or}\quad
W=\operatorname{diag}(1,w,w),\qquad
w^2=\frac{1-e^{-b(Q-1)}}{1-e^{-bQ}}
$$

on a ready answer or wait respectively. The sign convention reports
$\omega$ positive for a negative advance of the two excited components.
After applying the filter, apply the native port turn if indicated.
The phase of the crossed edge acts as a scalar on this triplet. It
cancels from the probabilities. A hold and a transfer can have
different turn directions.

Why does this product give the likelihood? The opposite sign starts
in the upper pair and stays in that plane. Each ordinary transfer
measures only the single left behind. The terminal strict sign is
scalar on the two different sectors, so conditioning on the opposite
output does not change the forecast. Given a prefix, the proposals,
spectator responses, integer updates and approval rule have identical
conditional factors in the competing models. Their *marginal* route
probabilities can differ. Multiplying the conditional probabilities
of all the travelling responses cancels successive normalizations,
leaving $\|v\|^2$ times common factors. The last work and phase
measurements have combined effect proportional to $|v_j|^2$
on this input. The work weight for a given $j$ and the split between
0 and 3 are common to every phase model. Therefore

- the likelihood of the whole record through cancellation is
  proportional to $|v_j|^2$,
- the probability of the tag group conditional on the entire
  prefix before the final work answers is $|v_j|^2/\|v\|^2$.

Only the first expression determines the primary score. For dephasing,
[the calculation](meter.py) propagates a density matrix, erasing only
coherence between distinct scores on each ready answer before a turn.
Every turn requires a ready mark. Erasing just before each turn suffices
because the intervening filters are diagonal. The upper-sector and
spectator laws remain fixed. [Independent replay](WITNESS.md#independent-check-on-the-unrestricted-releases)
uses the native measurements without reading the actual terminal tag
in advance.

## Testing all rates, including aliases

The prediction $P_*$ at 0.0625 is fixed before the phase data.
For any fixed alternative $P_\omega$, including its rule for counting
time, $\mathbb{E}_\omega[P_*/P_\omega]\le1$. This follows by summing
over the support of the observed records, including the stopping rule.
The probability of a likelihood ratio of at least 100 is at most 1%
under that alternative. The numerical 99% set retains every step
whose log likelihood relative to the reference could be at least
$-\log 100$. A true parameter in the stipulated family is excluded
with probability at most 1% in exact arithmetic. This is a pointwise
inversion. The panels and different diagnostic comparisons have no
simultaneous 99% claim. There is no assumption that the phase model
is unique among all possible models.

Every counting rule uses integer counts. Search $[-\pi,\pi]$ once.
Adding a multiple of $2\pi$ cannot be distinguished. Applying a
ready filter inserts a power of $z=e^{-i\omega}$ into the excited
components. The recorded component at the end is a finite polynomial
in $z$. For the rate **away from home** keep the fixed phase on
home-0 ticks and vary the power only elsewhere. A second implementation
[shifts the ground coordinate](alternative.py) with the opposite
phase, which preserves the squared modulus. In that implementation
the likelihood at zero rate must reproduce the disabled-phase control.
All filters, including their price dependence, remain calibrated
when changing which answers advance the clock.

For the alternative counts, keep the powers inserted **after the
first mixing turn through the last mixing turn**, including the
filter immediately before that last turn. The two axial ports
1 and its opposite preserve the ground line and its orthogonal
plane. Indeed the [two triplet projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/19a2353ac22c1925246c571cea4ad69502eebd5a/model/candidate_laws/chime/ports.py)
sum to the projection perpendicular to their axis. Each kills the
axis, which is the ground line of [Duet's score](../../candidate.py).
Earlier shifts act on a pure ground input. Later shifts multiply
the selected terminal component by a common phase or leave it
alone. Neither changes its probability.

The alternative reader counts a history as `varying` when this
interval contains a counted shift. This gives a possible dependence
on phase. Cancellations inside the interval are allowed. Of the
6,144 free trials, 2,852 qualify for counting all questions or
turns and 1,977 for ready marks at home. Trimming only exactly
zero coefficients previously gave 3,581 and 3,504 on one build.
Roundoff at the axial ports changed those counts across machines.
Factoring the phases by the ports changes the numerical upper
bounds and leaves the retained intervals unchanged. A
[direct check](test_alternative.py) keeps all phases on the
excited components and compares all three terminal probabilities.

The [interval search](frequency.py) bounds the log likelihood over
cells, including between grid points. For one amplitude written as
$u(x)=\sum_k c_k e^{-ikx}$ set $a=|u|^2$ and $S_j=\sum_k|c_k||k|^j$
with $S_0=\sum_k|c_k|$. Then $|a''|/2\le S_1^2+S_0S_2=M$.
At cell centre $x$ with half-width $h$, put $D=a(x)+Mh^2$.
Taylor's inequality and the tangent bound on the logarithm give,
for $|s|\le h$,

$$
\log a(x+s)\le \log D+s\,a'(x)/D.
$$

Sum the derivatives over the trials **before** taking the absolute
value times $h$. Subtract the log reference likelihood, including
any difference at the nominal rate between clocks. Bisect all cells
that might reach the threshold or improve the sampled maximum. The
final grid width is about 0.000012 radians. The code uses floating
point with a small guard at pruning. These are numerical enclosures,
without a machine-checked rounding proof.

## Reproduce the records

Run from the repository root with assertions enabled. The first two
commands replay all random draws and check the decompressed bytes.
The remaining commands can use the archived [free](release.json.gz)
and [guided](delay.json.gz) records directly.

```sh
python -m model.candidate_laws.duet.openwave.free_age.release
python -m model.candidate_laws.duet.openwave.free_age.delay
python -m model.candidate_laws.duet.openwave.free_age.analysis
python -m model.candidate_laws.duet.openwave.free_age.alternative
python -m model.candidate_laws.duet.openwave.free_age.guided
python -m model.candidate_laws.duet.openwave.free_age.price_calibration
python -m model.candidate_laws.duet.openwave.free_age.refusal
```

The [payment audit](PAYMENT.md#reproduce) and [replay](WITNESS.md)
give the other commands and their receipts.
