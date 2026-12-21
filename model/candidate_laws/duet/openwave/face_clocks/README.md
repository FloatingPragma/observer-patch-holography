# Five clocks and a disappearing traveller

Duet L0 · 22 December 2026 · 1, 2a and 2b · OW-03, OW-27 and OW-30

**Moving one opposing load outside a group of five observers
changes how many ticks they count between the same two kinds of
meeting.** It also changes which journeys can finish. Accounting
for the lost journeys predicts the change in the five clocks.

[Preparation and settlement](SETTLE.md) · [Draws](SAMPLE.md) ·
[Observer 1's next question](LOCAL.md) ·
[Three clock ratios](CYCLE.md) · [Phase from cancellation](PHASE.md) ·
[Two signs and their work](PAIR.md) ·
[Earlier two-home test](../second_visit/README.md)

## 1 · Change one recorded cost and keep all prices fixed

Observer 0 sends a double or a vacancy to 6. Give homes 1, 4 and
15 the opposite type. Put one more opposite at either 16 or 12.
Both lie outside the group. The opening records show a unit change
in squared load deviation at each of those two homes, with opposite
signs. Total reserve, signed load and total cost agree. The names
**near** (16) and **far** (12) in the code refer only to whether
the extra home can cancel with 6 directly. No radius is assigned.

Keep launches giving phase tag 4 at the new single at 0. The first
question at 6 after launch must concern face 5, whose participants
are 0, 1, 5, 6 and 15. Each can identify this start. The joint
selection probability per original opening is
$.04691792\ldots\times 5/33$. Keep every answer at this meeting.

Now follow the free comparisons. The next question on this face
ends the interval successfully, even if somebody waits. A refund
to 0 or a cancellation at 15 or 16 before then counts as a loss.
All four outcomes enter per start. On success count each home's
questions $Q$ and ready marks $T$ **strictly between** meetings.
A loss provides no common end for the five clocks. The settlement
check accounts for every continuation through a strict repair and
delivery on this domain.

## 2a · What one placement predicts at the other

In the 12 preparation, flag a return if both participants approved
any load comparison on 6–16 during the interval. Neither has spare
reserve. The attempted transfer leaves the traveller at 6. With
the opposing sign at 16 that same approval would cancel it.

Until such an approval the two preparations admit exactly the
same proposals, answers at equal prices, turns on the traveller,
holds and competing exits in this comparison. Other hands stay in
the upper sector with a fixed ready probability. Their internal
orientations need not match. Use the same random inputs up to the
first difference. For **any** event $A$ in the five clocks' words,

$$
P_{16}(A,\text{return}) =
P_{12}(A,\text{return},\text{no flagged approval}).
$$

This is a finite implication for the measured clocks. It also
holds with the same subsequent cancellation detector at 15 before
any further question at 6. It does not identify the full journals
under the two preparations. They can directly disclose the moved
load. No clock or source response was fitted.

### Direct comparison

Each placement has 65,536 simulated conditional starts per sign.
The prediction from 12 retains the **original denominator**.
The two panels used independent draws.

| Sign at launch | Returns at 12 | Predicted returns at 16 from 12 | Observed returns at 16 |
| --- | ---: | ---: | ---: |
| Double | 28,937 | 21,112 | 21,078 |
| Vacancy | 28,812 | 20,909 | 21,236 |
| Both | 57,749 | 42,021 | 42,314 |

Here are the interior ready counts per successful interval for
doubles. The conditional means use only the corresponding returns.

| Observer | At 12 | From 12 after removing flagged returns | At 16 | Calculated at 16 |
| --- | ---: | ---: | ---: | ---: |
| 0 | 2.217 | 1.617 | 1.646 | 1.622 |
| 1 | 2.394 | 1.745 | 1.781 | 1.757 |
| 5 | 2.377 | 1.732 | 1.786 | 1.757 |
| 6 | 1.483 | .817 | .833 | .819 |
| 15 | 2.019 | 1.477 | 1.493 | 1.486 |

For each sign we tested the return fraction, 6's final ready
fraction and all ten interior means. The largest absolute difference
between the two independent draws after selection is 2.51 empirical
standard errors. The largest against the calculated model across
both signs and placements is 2.12. The [receipt](compare.json)
gives every residual, including the uncorrected contrasts. These
are descriptive comparisons of correlated readings. Standard errors
use independent launches, conditional means with their own success
counts and addition of variances across independent arms.

### Predicting the clocks before looking inside

The [cancellation measurement](PHASE.md) goes further. Six detector
outcomes at 15 and the number of intervening questions at 6 suffice
to infer the phase of the ready filter and the survival map, in a
specified two-level model with a common detector. The inversion
sums the answers at both meetings. With the specified proposal
mix it also predicts the interior means above. The rarest probabilities
are calculated. The samples do not resolve that inversion.

An independent [forward calculation](forecast.py) uses the
[previous first-visit calibration](../second_visit/visit.json).
Let $R,W$ be the unnormalized maps for ready and wait at 6,
$H$ the hold turn, $d$ the upper ready rate, $f=25/165$ the face
probability per question at 6, and $h=13d/165$. With $k=5$ at 16
and $k=3$ at 12, the map for one question surviving inside is

$$
K=(1-f)(R+W)+h[HR-(k+1)R].
$$

The first face gives $x=(R+W)x_{\rm launch}$ when its answers are
summed. With $G=(I-K)^{-1}$ the return probability is
$f\,\mathrm{tr}(Gx)$. The series converges since each new question
has probability at least $f$ of ending the interval. For any marked
subset of interior answers with map $D$, the mean count on return
is $\mathrm{tr}(GDGx)/\mathrm{tr}(Gx)$. This sums over every possible
location of the marked answer. In particular $D=K$ counts all
interior questions at 6 and $D=K-(1-f)W$ counts its ticks.

For 0 and 15 the interior questions shared with 6 each have weight
55/165 before approval. For 1 and 5 the only shared opportunity
with 6 is the meeting itself. Correct the shared maps for the hold
and exits. Count the intervening offers excluding 6 by the
[separate exposure identity](CYCLE.md). The [full forecasts](forecast.json)
include both starting answers, both signs, the losses and a changed
proposal control.

## 2b · What an observer can infer

The five observers identify the same endpoints and agree on the
fate of the same sign. They can recover relative contact rates.
The first three-ratio test missed its prediction in both placements.
An [independent check](CYCLE.md) did not reproduce that deficit.
The source-dependent clock changes here are accounted for by
selective loss at fixed local prices. A single common change
of speed with uniform attenuation fails the detector comparison.
A local material oscillator with a changed cancellation opportunity
accounts for these readings.

The [source-clock comparison](../../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean#L10)
distinguishes declared accrual per index from accrual by proper
length. This experiment supplies neither a unique proper length nor
the [fixed-volume premise](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L35)
of the [stationarity theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360).
An independent matched light return or bent bearing at measured
range is still required for the metric test. The [rest-frequency
identification](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
also needs an inertial mass standard. There is no measured spatial
wavelength in this comparison.

## Reproduce

From the repository root, with assertions enabled, run

~~~sh
python -B -c "from model.candidate_laws.duet.openwave import face_clocks as f; f.verify()"
python -B -m model.candidate_laws.duet.openwave.face_clocks.pair
python -B -m model.candidate_laws.duet.openwave.face_clocks.local
~~~

This checks the [integer support](settle.py), direct [simulation](sample.py),
[clock means](compare.py), [independent sampler](repeat.py) and
[detector inversion](phase.py) against the recorded results.
