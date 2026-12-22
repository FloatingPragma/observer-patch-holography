# A probe can read what all twelve port sums miss

**The twelve sums determine the face credits. They do not determine
the reading of a charged traveller.** Two histories have the same
twelve sums, the same current loads and prices and the same total seam
cost. A subsequent crossing gains three units in one and costs one in
the other. A second detector, the tag frequencies at 6, separates them
even when only the detector outcomes and the success flag are scored.

[Exact comparison](silent.py) · [Receipts](silent.json) ·
[Sampling](silent_sample.py) · [Native runs](silent_sample.json) ·
[What the sums predict](GAUSS.md)

## 1 · A writing with no net port reading

Use [Duet L0](../../SPEC.md). Separate homes 0, 1, 2, 3, 4, 6, 7 and 16
from the remaining twelve. Six edges cross this division, one per
participating home. In inside-to-outside order they are 1–5, 2–9,
3–8, 6–15, 7–17 and 16–11. Each inside endpoint starts with load $1-s$
and each outside endpoint $1+s$, where $s=\pm1$. Add the probe pair
at **unused** homes 0 and 10 with loads $1-t$ and $1+t$. Start all
other loads single, all seams blank, all reserves 3 except 4 at 0 and
10. All hands are upper tag 4 except the probe at 10.

Cancel the six pairs on their crossing edges, using strict setting 0.
Each cancellation writes one unit in magnitude, leaves two singles
and adds half a unit to each participant. Write $m$ for the indicator
of the inside group. With [the earlier orientations](GAUSS.md), the
resulting seam list is $s D^T m$. Each pentagon enters and leaves
equally often, so $C^T e=0$ **on all twelve ports**. Every face
would be stable. Reversal changes every written sign and preserves
the six units of cost.

Move 0→6 and 10→15. These are fresh links. At strict setting 0 on
6–15 both probes now have reserve 3.5. The only nonzero port sums at
the entrance to this contact are $t$ times $(1,-1,-1,1)$ at ports
4, 5, 9, 11. They agree between the two writings. The edge cost is
eight and there are twelve spare halves in either preparation.

## 2a · Two measurements on the same crossing

From the [independent calibration](../calorimeter/README.md#1--calibrating-the-subtraction)
the predicted components of the entrance value at 6–15 are

$$
(C K C^T e)_{6,15}=11t/30,\qquad
(D^T G q)_{6,15}=s-11t/30,\qquad q=a_{\rm now}-a_{\rm opening}.
$$

The second uses the displacement of loads relative to opening. It
supplies exactly the information missing from the first. The crossing
changes that edge by $t$. Its seam bill must be $1+2st$. Subtract
this from the two freed units of load cost to predict the **net**
credit to the two crossing participants.

For the second test, take the standard opening at 10 and three more
preparations multiplying its upper components by $i^k$, $k=1,2,3$.
Require first approval on each of the two moves and the final meeting.
The travelling hands undergo readiness filtering at launch and again at
the final meeting.
An approved move exchanges the two hands, measures the one left at
the new single and keeps the moving one. The earlier writer outcomes
can affect admission. They cannot alter the new travelling ray
conditional on first approval. On a clean shot, 6 and 15 each have
three ready ticks across their writing, probe move and probe meeting
plus any ticks on failed **writing** attempts. The reading is at
their second strict comparison.

Let $X_k=P_6(0)-P_6(3)$ and $Z=(X_0-X_2+i(X_1-X_3))/2$. The comparison
sums the 225 terminal work and tag possibilities and independently
reads the native analyser. The entering hand from 15 sees the adjoint
link. At fixed $t$, reversing the writing therefore predicts
$Z(+)/Z(-)=\exp(-5i/9)$. The complex comparison uses four settings,
not just a single probability.

| $s$ | $t$ | Net credit | $P_6(0)$ at $k=0$ | $X_0$ | $X_1$ |
|---:|---:|---:|---:|---:|---:|
| + | + | −1 | .481114 | .358834 | .102090 |
| − | + | 3 | .427209 | .251025 | .275991 |
| + | − | 3 | .502653 | .271203 | .401809 |
| − | − | −1 | .376300 | .018495 | .484417 |

The predicted rotation holds for both signs of the probe. Preparing
upper tag 4 at 10 removes the difference. Merging tags 0 and 3 at 6
also removes it, even retaining the two work readings and the partner
tag. The strict price records themselves remain informative. Reversing
both signs leaves the net credit unchanged. As in the [separate phase
test](PROBE.md), a model using crossing work **and** probe sign still fits.

## Counting every shot

Prescribe the contacts, repeating each through approval. Every waiting
answer stays on its local journal. Allow every outcome of the six
writing contacts. Use $t=-1,k=0$. Score +1 on tag 0, −1 on tag 3
and zero on all other tags at 6. Score **zero** if any of the two probe
moves or their final meeting needed a retry. Finish those runs too.
The three success flags can be compared at the final meeting. The
denominator is every opening. This is a supplied experiment with
native instruments. Its frequency says nothing about finding the
contact sequence in free evolution.

During writing both hands at 6 and 15 start upper. Their waits act by
scalars and do not change the distribution at eventual approval. Sum
over the two work readings and both tags at that contact. Each old
hand gives mean readiness .945046 at its probe move. Multiply the joint
mean by both incoming probe readiness factors and their subsequent
joint readiness at the final contact. The predicted probability of
needing no retry on the three probe contacts is .602441 on **both**
arms. There are 1,024 independent shots per sign and batch.

| Batch | Sign | Tag 0 | Tag 3 | Retry | Predicted score | Observed ± one standard error |
|---|---:|---:|---:|---:|---:|---:|
| First | + | 347 | 128 | 398 | .16338 | .21387 ± .02022 |
| First | − | 227 | 216 | 406 | .01114 | .01074 ± .02056 |
| Repeat | + | 319 | 141 | 406 | .16338 | .17383 ± .02024 |
| Repeat | − | 229 | 229 | 409 | .01114 | .00000 ± .02091 |

The first positive arm ran high by 2.51 model standard errors.
Under the predicted three-outcome score, the probability of an
absolute discrepancy at least that large for this arm is .01253.
It is the sum of the corresponding coefficients of
$(p_-+p_0 z+p_+ z^2)^{1024}$, with the exponent offset by 1,024.
This observation prompted the separate repeat with a fresh seed.
Both signs in that batch were within .54 model standard errors.
The two contrasts were .20313 ± .02884 and .17383 ± .02910 against
.15224. Keep the two batches separate. These samples check a single
setting. The phase ratio above comes from the four-setting calculation.

## What can be inferred

The final twelve sums alone lose information about the traveller's
phase and the price of crossing. The earlier displacement supplies that
information in this experiment. The contribution is static between
matter movements. In particular 6 and 15 themselves participated in
writing this seam. Their full pasts, including the intermediate port
sums, need not agree. Only the specified later readings were matched.
There is no demonstration of a radiated transverse mode, an elementary
particle, a physical unit of charge or a signal speed.

## Can a new receiver see the difference?

**Yes, via a travelling probe.** This is a separate conditional
calculation. [Detector at 0](outside.py) · [All branches summed at
the final contact](outside.json). It addresses the fact that the
first detector at 6 helped write the crossing.

Keep the six writing pairs, probe signs and hand preparations. Use
doubled reserves 6 at 0, 8 each at 6 and 15, 10 at 10, 6 elsewhere.
Move **only** the probe at 10, via 15 to 6. Both earlier writers' hands
leave the moving path. Before the crossing, the twelve sums agree
between writings and the two crossing reserves are nine half units
each. Its seam bill $1+2st$ leaves either ten or six half units each.
Make four approved reserve offers from 6 to 15. They all pay or all
return empty, leaving six halves at 6. Finally cancel at 0–6.

Use strict setting 0, the moving settings for the probe, and the
indicated reserve direction. Take ready responses throughout and
work answer 3 and tag 4 on earlier receiving singles. All specified
branches have positive probability. There is no intervening proposal.
At its **first question**, home 0 sees the same local loads at fixed
$t$, reserves $(3,3)$ and a blank edge. All its other edges are also
blank. Both approval probabilities and the terminal distributions
merging tags 0 and 3 agree between writings. Only the phase frequency
comparison below is used to distinguish the arms at 0.

| Probe sign | Joint approval on the last contact | $P_0(0)$ for $s=+1$ | $P_0(0)$ for $s=-1$ |
|---|---:|---:|---:|
| + | .919602 | .524556 | .471093 |
| − | .917591 | .290409 | .199113 |

The probabilities use $k=0$ given approval. The four-setting ratio
is again $\exp(-5i/9)$, and the upper-only control removes the
difference. Different intermediate prices multiply a ready branch
by a common scalar on the participating hand, which cancels upon
normalisation. A detector reading the entire inherited contact history
could also see the earlier payment sequence. This experiment identifies
a response carried through two prescribed moves. It does not test
free transmission through empty space.
