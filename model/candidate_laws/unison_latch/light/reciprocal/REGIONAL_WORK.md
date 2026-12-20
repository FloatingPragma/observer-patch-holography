# One source at two radii

**The clock's predicted score can offset the radius difference in
one preparation comparison. A second comparison at the smaller
radius rejects positive combinations of the tested stock, field
and hand scores.** Use the L1 202612929 records already acquired,
on observer 8's first active write, at the first closing cut for
each home. The local reference interval is $\pi/(6\ln3)$. The
calibrated proper geometry remains a premise of this comparison.

[Regional entropy reader](regional.py) · [Regional work reader](regional_work.py) ·
[Same-cut witness](WITNESS.md) · [Conserved record flux](Balance.lean) ·
[Return chart](RETURN.md)

## 1 and 2a · Fixed comparison at each radius

Use the same two angular cuts of the supplied shell as the regional
entropy reader. The small set at $0.40$ is $\{4,8,11,12\}$, the
large set at $0.58$ also includes $0,16$. In the flat comparison
calibrate distance by the chord length $2R\sin(a/2)$. In the static
patch use the supplied spatial curvature $H$ and

$$r(a)=H^{-1}\arccos[1-(HR)^2(1-\cos a)].$$

Here $R=0.995/6$ in the supplied wall light-period units. For a ball
of radius $L=r(a)$ set the weight to zero outside, and inside use
$W_L(r)=(L^2-r^2)/(2L)$ in the flat case or
$W_L(r)=(\cos(Hr)-\cos(HL))/(H\sin(HL))$ in the patch. These are
the specified geometric kernels of the comparison. Dates of the
contacts and ranges between instruments do not follow from these
assumed radii alone.

To make the field comparison explicit, split each seam's score
equally between its two participants, then multiply each share by
that home's $W_L$. The seam weight is $(W_i+W_j)/2$, including
zeros outside. Split a corner's potential equally between the
homes incident to that corner. Both conventions count a shared
contribution exactly once on the entire sphere, and remain fixed
at both radii and across all preparations. For sensitivity use
direct geometric weights at the edge midpoint and corner in a
separate comparison. This second choice keeps the home scores and
flux unchanged.

Read the first offers and actual signed gains from each acquired
history. The opening links are predicted by the powered entrance,
and its zero entering electric reading gives
$E'=fY-B/3$. Use the [independent field reader](../../../unison_loom/reader.py)
to evaluate $B$ from the predicted opening loops. Then calculate
the new link by the declared drift and its closing loop gradient.
Keep the observer-recorded close and detector information as
separate comparisons. The scores are the radial debit $f^2/12$,
the quadratic electric reading $K'=\|E'\|^2/2$, change of loop
potential $\Delta V$, and the action's corrected score
$K'+\Delta V-\langle E',B'\rangle/6$. These are calibrated
only in the declared field units. A regional conservation of
physical field energy, including boundary work and the finite
integration remainder, has not been established from them.

For the independent clock-score comparison, use the first offers
and local encounter order to propagate the calibrated triplet and
doublet analyser predictions. The declared strict gate changes
inter-block correlations, but leaves unconditioned block-diagonal
score probabilities unchanged before the closing read. Thus for
the Spindle score $G$ the record-based forecast follows the two
individual block transports through their ports and links. After
the observed read mask, measure the prescribed reset score on each
read hand and the uninterrupted score on the others. The calculated
pre-read and post-reset scores are relative to the common opening
score. No hidden amplitude of the original run or random seed is
read. Neither prediction is an independently measured energy.
The difference during reset is a separate work question.

For the classical stock the exact identity of [Balance](Balance.lean)
gives $e_i+h_i=e_i^0+\sum J_{ij}$, where $h_i$ counts strict
receipts and $J$ carries the deviation on odd movements. With fixed
weights, $\sum_i W_i(e_i+h_i-e_i^0)=\sum_{ij}(W_i-W_j)J_{ij}$
on all forty first writes. In particular the initial local stock
does not vary inside either chosen radius in these comparisons.
The weighted flux agrees with the change in weighted stock at
both radii to numerical precision. The nonuniform weight counts
transport inside the cut as well as flux across its boundary.

## 2a · Results with the fixed static patch weights

The two mixture shifts are $9\rightarrow5$ and $5\rightarrow21$
in the same 40-answer reference. For each shift average the
eight acquired orientations at each placement and subtract the
origin mean from the destination mean. The following table uses
the distributed field convention; all numbers are in the supplied
kernel and score units. The third value is the larger-radius
contrast minus the smaller-radius contrast.

| Score | 9→5 at .40 | 9→5 at .58 | Difference | 5→21 at .40 | 5→21 at .58 | Difference |
|---|---:|---:|---:|---:|---:|---:|
| Classical ledger | −0.00325245 | −0.01510122 | −0.01184876 | +0.00530006 | +0.02297618 | +0.01767612 |
| Radial debit | −0.00265411 | −0.00561596 | −0.00296185 | +0.00291006 | +0.00660033 | +0.00369027 |
| Kinetic | −0.00322465 | −0.00657017 | −0.00334553 | +0.00288320 | +0.00639719 | +0.00351398 |
| Potential change | −0.00001855 | −0.00007795 | −0.00005940 | +0.00024614 | +0.00065621 | +0.00041008 |
| Field sum | −0.00324319 | −0.00664812 | −0.00340493 | +0.00312934 | +0.00705340 | +0.00392406 |
| Corrected field | −0.00337397 | −0.00675334 | −0.00337938 | +0.00296076 | +0.00646908 | +0.00350832 |
| Clock before read | −0.00171081 | +0.00076338 | +0.00247419 | +0.00158144 | −0.00117859 | −0.00276003 |
| Clock after reset | −0.00082889 | +0.00245559 | +0.00328447 | +0.00085058 | −0.00229238 | −0.00314296 |
| Change at reset | +0.00088192 | +0.00169221 | +0.00081029 | −0.00073086 | −0.00111378 | −0.00038292 |

These numbers are finite floating-point evaluations of the declared
models on acquired reports; they are not interval enclosures or
new detector results. Field and clock scores have different
normalizations and their combination requires an independent
calibration. The exact classical ledger continuity identity does
not establish that combination.

## 2b · A two-radius falsification on the stated readers

For 9→5 the [regional reader](regional.py) gives equal entropy
derivatives at the two radii. Including the calibrated hand outcome
probabilities gives $s_{.40}=s_{.58}=-0.86207484$ nats per unit
probability mass. Without the hand, the slopes are both zero.
The ledger and field scores each predict a negative difference
between radii if assigned a positive conversion. The clock-score
contrast alone is positive and can cancel that difference. For
example, with only ledger and pre-read clock, a ratio of 4.78895
clock units per ledger calibration is required in the patch; with
the post-reset score it is 3.60751. These are values inferred
from the required equality and cannot count as independent
calibrations.

For 5→21 the same calibrated entropy reader gives
$s_{.40}=-0.05310888$, $s_{.58}=+0.02361445$ nats. For the
word-and-orientation reader both slopes are $-\ln3$. For the
observed full first-write register both are $-3\ln3/4$.
On the smaller radius every listed static score of the classical
ledger, radial debit, kinetic, potential change, corrected field
and either pre-read or post-reset hand is positive. Thus no
nonnegative linear combination of these scores can reproduce
the negative entropy derivative of any of those three readers
at that radius. For an independently calibrated bulk score of
this form, the absolute first-law discrepancy is at least
$0.05310888$ nats on the calibrated-alphabet comparison, before
including experimental uncertainty. The inequality applies to
the small-radius reading without fitting the first radius
difference. Both flat geometry and direct midpoint/corner weights
preserve the same sign. The positive clock contribution to the
9→5 radius difference alone does not repair this second premise.

The change of the clock score during reset has the opposite sign
on 5→21; a proposal to use a receiving reservoir for it must
establish a measured score of that reservoir, its sign and the
regional work balance. Summing both pre-read and post-reset
clock scores would count the same hand twice. The same warning
applies to the radial probe debit and the kinetic kick it pays.
These results leave open a different physical entropy algebra,
a region with a physically established volume, stress terms with
independently measured signed contributions, and a different
conserved regional work accounting. They exclude the positive
source sum on the stated readouts and kernels. No law change or
new settlement was used.

Run the archive reader from the RER root with its analysis
environment:

~~~sh
.venv/bin/python -m model.candidate_laws.unison_latch.light.reciprocal.regional_work
~~~
