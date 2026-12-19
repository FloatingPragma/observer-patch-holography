# When does a distant report give away an opening?

**1 · Settled records, 2a · measurements, 2b · shared geometry.**
Home 0 and home 319 can hide one choice in their shared opening
records and ask when twelve groups of reporters first give it away.
Across four complete Unison Loom spheres, **three directional
coordinates and a common delay** describe these decision times.
On one common scale, withholding one detector at a time gives
**5.22 writes** of root mean square error on loop decisions. The
average of the other detectors gives **9.86**.

The distinction between a decision and a light signal matters.
Two opposite pairs on one sphere decide at (20, 32) and (30, 43).
Even changing the clock cannot make the two midpoints agree
exactly. A curved screen also predicts later readings well.
These records give an observer a useful set of coordinates.
Physical depth, expansion and gravity remain open. Loom is a
candidate. Arc is the reference. The final law is open.

[Plan and sequence of choices](DELAY_PLAN.md) · [Detector](DELAY_READER.md)
· [Finite bounds](DELAY_PROOF.md) · [Lean](Delays.lean)
· [Settlements](manifest.json) · [Archive](https://floatingpragma.ai/experiments/lss202-data.html#data-loom)

## Replay the comparison

From the repository root, run

```sh
python -B -m model.candidate_laws.unison_loom.delay_view loom-delays.html
```

Open the file locally. Select L2-8093, question 3 and loop detector 7.
Advance through the origin labels. For every detector that has yet to
decide the replay uses the next label. At 44, eleven other detectors
predict 35.65 for detector 7. Its report gives 34. Switch to the
electric readings, change the hidden detector or rotate the bearings.
The arrow gives the directional part of the prediction about the
reader's origin. Its length is in writes. It tracks the estimate as
information arrives, without identifying a moving body.

The [viewer](delay_view.py) uses each settlement's own reports.
The frame for each pair of settlements comes from the other pair.
The slider replays evidence by local label after delivery. It makes
no claim that home 0 possessed all those reports at that label on
its own clock.

## 1 · What the two observers share

Use the [unchanged deliveries](manifest.json), SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Both recipients verify the same active records. Match each report
by origin, local write and address, preserving the order of local
writes and transactions. The four L2 histories 6093, 7093, 8093 and
9093 have 320 homes each. Use active labels 1 through 44, the
common window. The four 80-home controls end at 25, 6, 18 and 9.
Their second receiver is home 79. All eight histories reach settlement.
No extra service, paired simulation or private state enters.

## 2a · What becomes readable

Each of twelve fivefold corners supplies one question about its five
opening contrasts. Keep all but one fair bit of their coarse settings.
Ask which of its two possible values better predicts the reported
loop measurements. Repeat with the electric reports. Each question
uses a separate mask of the same archive. The wiring, grouping and
two calibrated responses enter this [instrument](DELAY_READER.md).
It knows which question it asks. The fit below gets only decision
times in fixed detector columns.

| Decisions in 44 writes | Correct | Wrong | Undecided |
|---|---:|---:|---:|
| Measured loops | 547 | 0 | 29 |
| Measured electric | 425 | 0 | 151 |
| Loops, alternative odds test | 565 | 11 | 0 |
| Electric, alternative odds test | 558 | 15 | 3 |

An undecided report gets 45 in a capped score. All wrong decisions
stay in. The twelve masks reuse reports. They cannot count as twelve
independent trials. At L1 only 14 loop and 15 electric decisions
occur out of 576 each with the primary instrument.

## 2b · Three directions from timing

Apply the [paper's delay instrument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1533)
with reversed sign. For question \(i\) and unit bearing \(n_j\) write

\[
D_{ij} = T_i - n_j \cdot X_i .
\]

The mean delay gives \(T_i\). The direction of \(X_i\) points toward
early readings. Its length gives their directional spread in writes.
Both include detector response. Equal origin periods and synchronized
labels are assumptions. The use of a mean and three angular components
has a precedent in [light cone cuts at null infinity](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.55.1971)
in asymptotically flat spacetime. The identification of these decisions
with light cone cuts would need separate evidence.

* **Which bearings?** Subtract row and column averages, restoring
  the grand mean. Join two columns when their remaining timings have
  positive inner product. The two halves of the loop table separately
  give the same 30 edges as the icosahedron. Its [slow rank-three
  band](CARRIER.md) gives the bearings up to rotation and reflection.
  The other rank-three band raises the joint error from 3.48 to 8.81.
  The response templates alone also yield this graph. The instrument
  carries real information about the wiring.
* **How many coordinates?** At 3.5 writes of joint root mean square
  error the pooled loop table needs four varying linear coordinates,
  even allowing fixed detector biases. The formula above suffices.
  Each sphere separately needs three directions if allowed a common
  time at four writes of error. The [bounds](DELAY_PROOF.md) also
  cover unequal detector clocks using only orders of decisions.
  These tolerances describe the data after inspection.
* **Where do the directions point?** The nearest bearing agrees
  with the address asked about in 48 of 48 loop fits and 45 of 48
  electric fits using all twelve detectors. The loop length averages
  14.33 writes with standard deviation 1.80. The question address
  entered the analyser. This checks consistency. It cannot establish
  discovery of an unknown source or a range in metres.

## Can one observer do this with one history?

Yes, with the alternative odds reader. Each of the four L2
histories independently gives all 30 edges from its own loop
decisions. In each, three directions are necessary and sufficient
for the order comparison below. Each detector may have its own
nondecreasing calibration. These tolerances are chosen per history.

| History | Primary missing / extra edges | First exact odds graph | Odds errors out of 144 | Tolerance in writes | Strict comparisons checked |
|---|---:|---:|---:|---:|---:|
| 6093 | 0 / 1 | 22 | 4 | 1.5 | 655 |
| 7093 | 1 / 0 | 23 | 4 | 1 | 666 |
| 8093 | 0 / 0 | 25 | 2 | 1 | 675 |
| 9093 | 1 / 1 | 25 | 1 | 1 | 672 |

The [replay](#replay-the-comparison) recomputes both graphs from
each prefix, coding a pending decision by the next label.
Each odds graph remains exact from the listed label through 44.
The primary graph agrees from 30 through 44 on 8093 alone.
The exposure of more of the graph measures the survey, without
implying growth in physical distance.

The [single-history calculation](delay_single.py) constructs the
directions and checks every comparison separated by more than
twice the tolerance. The regular layout enters at the end to
score the recovered edges. The [certificates](delay_single.json)
use all decisions, including errors. The detector calibration
uses the record through the label being read. The geometric fit
can use the whole settled history. The predictions below use
separate tests with data withheld.

## Predictions with measurements withheld

First expose only four bearings chosen for their separation. For
the regular frame these are 0, 1, 4 and 6. Solve for the four
coordinates and predict the other eight. Loop error falls from 9.37
for the four-reading average to 6.58. Excluding the detector at the
question address from both fit and score, choosing four again, gives
6.22. Electric error falls from 9.87 to 9.42. A [separate fit](delay_chart.json)
learns three continuous directions from the first two spheres.

Next omit one detector per fit. The [bounds and errors](delay_rank.json)
are in writes. The joint column uses all twelve measurements in each row.

| Instrument | Joint | Predict one from eleven | Average of eleven |
|---|---:|---:|---:|
| Loop | 3.48 | 5.22 | 9.86 |
| Electric | 5.04 | 7.56 | 9.75 |
| Loop odds | 2.31 | 3.46 | 9.80 |
| Electric odds | 3.19 | 4.79 | 9.99 |

Finally use **only decisions through 24** at eleven detectors to
predict the **sign of the later measured contrast** at the twelfth.
Learn the timing frame and probability curves on 6093 and 7093.
Score all 5,760 signs per meter at labels 25 through 44 on 8093
and 9093. Smaller mean squared probability error is better.

| Prediction | Loop | Electric |
|---|---:|---:|
| Common delay | 0.08468 | 0.16555 |
| Three slow directions | 0.08082 | 0.16432 |
| Other band | 0.08458 | 0.16550 |
| Distance along screen edges | 0.07980 | 0.16447 |
| Angle on a round screen | 0.07973 | 0.16455 |

The slow directions predict variation among later loop readings.
The electric check is inconclusive. The small advantage in loop
score over a common delay also admits zero under a conservative
error bound. A screen gives comparable predictions. See the
[noise tests and controls](DELAY_READER.md#later-signs).

## Can the modular clock make these light arrivals?

Opposite bearings must have the same pair sum in the time variable
of the delay formula. On L2-6093, question 10, each label of the
sorted pair at detectors 5 and 6 is earlier than its counterpart
at 1 and 2. All four decide. At least five writes of tolerance
per reading are necessary under **any one strictly increasing
conversion**. [Proof](Delays.lean) · [All pairs](delay_clock.json)

For a flat slicing with constant expansion per write \(g\), test
the additional assumption of equal proper periods and conformal
labels \(f_g(t)=(1-e^{-gt})/g\), with \(f_0(t)=t\). The necessary
uniform allowances from all opposite pairs are

| Rate per write | At least, in writes (rounded) |
|---|---:|
| −0.01 | 5.98 |
| 0 | 6.25 |
| 0.0001 | 6.25 |
| 0.01 | 6.52 |
| 3.00455 | 13.50 |

The last line identifies \(g\) with \(2\pi\theta/\log 3\) using the
[hand calibration](MODULAR_CLOCK.md) from L1. This identification
adds a physical hypothesis. Even a noiseless loop template needs
four writes at zero rate. The [clock test](DELAY_PROOF.md#opposite-pairs)
rules out treating these raw decisions as exact arrivals under
the specified conversion. It gives no estimate of cosmic expansion.

Even a different monotone calibration per detector, kept fixed
across the four histories, leaves a [sharp minimum error](DELAY_PROOF.md#opposite-pairs)
of four writes for the primary loop table and two for the odds
table. This stronger freedom allows a smaller error than the
common clock. These are maximum absolute errors of a joint fit.

The [separate clock comparison](DELAY_HORIZON.md) drops
the assignment of opposite detectors. It allows each clock
its own offset, gain and exponential rate. If every rate
is at least the modular conversion of 0.454 radians per
write, some primary loop reading needs at least 6.73 writes
of allowance, for every possible pairing.

**The missing comparison.** For the same identified emission,
calibrate the directional response delays independently of its range.
Compare opposite returns on the receiver's own hand with the
predicted delay and a repeat at another hand reading. Require one
clock conversion to predict the change and the signal frequency,
including a static curved screen control. A growing set of resolved
directions alone leaves the distances between sources undetermined.
The [return budget](ECHO_BUDGET.md) limits which comparisons fit
inside these histories.
