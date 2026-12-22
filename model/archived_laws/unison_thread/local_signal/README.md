# Which readings can one Thread observer predict?

**An ordinary local comparison carries information about an
offer two contacts away. A prepared reply can also change a
later reading.** On a longer ordinary history, one home
distinguishes two variations in the loop response and a charge
term with a calibrated zero. Allow a free zero and the charge test
becomes inconclusive. The [single-observer field test](FIELD.md)
includes all three fresh failures of the combined criterion.

[Replay and custody](REPLAY.md) · [Law](../law.py) ·
[Timing and depth](../signal_clock/TETRA.md)

## 1 · 2a · 2b. Predictions on ordinary independent starts

[Fixed plan](PLAN.md) · [Measured windows](view/manifest.json) ·
[Results](report.json) · [Reader](read.py) · [Independent computation](test_reader.py)

We settled 512 random 80-home spheres and 24 random 320-home
spheres with Thread. All 13,835 active writes and 5,986 strict
repairs enter the contact study. Each active write advances that
home's modular reference by $\pi/(6\log 3)$. Both end receivers
verified a common active history on each sphere. One receipt per
home gives the address and seal. Matching write labels identify
repair rounds. These labels alone give no flight duration.

On the pentagon containing home 0 take homes B, M, A, D, E in
order. They are 0, 4, 8, 12, 16 on L1 and 0, 16, 32, 48, 64 on L2.
On the other pentagons start at the lowest home and proceed via
its lower ring neighbor. A guess uses only the designated home's
readings. The distant answer is checked from the common records.
The field comparison uses the first write on each of twelve
pentagons. The contact comparison uses every active write on
pentagon zero. No choice depends on a successful response.

| Receiver and question | Correct / guesses | Log evidence | Control log evidence |
|---|---:|---:|---:|
| B from contact, did M beat A? | 760 / 1,104 | 78.20 | −2.96 |
| A from contact, did M beat B? | 766 / 1,087 | 91.97 | −0.62 |
| B from loop, who won M–A? | 3,829 / 6,432 | 166.37 | −288.96 |
| B from loop, who won A–D? | 3,885 / 6,432 | 203.04 | −403.72 |

Each exceeds the individual threshold $\log 1000=6.91$.
So do the separate L1 and L2 readings. At B = 0 alone the loop
predictions are 325/536 and 332/536. A single new observation
can be wrong. The tests aggregate across starts.

**Contact.** A receiver sees M bring a vacancy, a single or a
double. Predict M lost, abstain or predict M won, respectively.
Abstentions have evidence factor one. B made a prediction on
8.0% of writes. The control uses the previous prediction.
The [finite monotonicity proof](MONOTONE.md) explains why
unrelated traffic can erase the effect but cannot reverse its
sign for fixed other directions. On 679 consecutive odd splits
toward B and 708 toward A the exact spare-unit prediction held.
[Lean](Monotone.lean) checks the finite load argument.

**Loop.** B uses two incident opening contrasts and the shared
four-component ring reading. Neither end of A–D is incident to B.
This is a shared instrument on the same write. At the first
opening the angles are independent standard normals in the
lower-address orientation. With a specified sign the conditional
mean of the complex phase is
$e^{-1/2}(1\pm i\,\mathrm{erfi}(1/\sqrt2))$. Use the unconditional
mean for the other unknown angles and the measured phases for B's
two links. Independence gives the mean of the ordered product by
multiplying the mean matrices in order. The [fixed score](PLAN.md)
uses the difference of the two predicted block-trace means.
Numerical integration against the native port operator agrees to
$2\times10^{-12}$. The control uses the next ring's answer.
This establishes information about a comparison at initialization.
It does not measure travel around the ring.

## A reply chosen after a local loop reading

[Reply plan](REPLY_PLAN.md) · [Sphere check](SPHERE_PLAN.md) ·
[Receipts](feedback_view/manifest.json) · [Scores](reply.json)
· [Preparation](feedback.py) · [Reader](reply.py)

The interaction stays fixed. The experiment supplies one
feedback rule. On write 1 A knows the sign $X$ of the A–D
comparison. Each B guesses that sign by the loop test, giving
$H$. Its key $K$ is the sign of the **sum** on B–M. M sees it
too. At write 2 order the two fresh errors so M wins exactly
when $KH=+1$. The controller can only exchange members of this
pair. A uses $XQ$ to guess $K$, where $Q$ is M's incoming load
at A minus one. A sees neither the assigned second order nor
the key in this reader. It can check both after delivery.

| Trial | Correct / guesses | Log evidence |
|---|---:|---:|
| Prepared, 2,048 spheres | 2,543 / 4,595 | 24.40 |
| A predicts one write early | 3,047 / 6,027 | −0.97 |
| A discards X | 2,306 / 4,595 | −1.52 |
| A guesses the next ring's key | 2,270 / 4,595 | −2.45 |
| Untouched, 512 other spheres | 546 / 1,117 | −1.62 |
| Prepared, B = 0 only | 200 / 375 | 0.24 |

Three prepared starts stopped early. Keep these as abstentions.
Coverage is 4,595 of 24,576 booked comparisons. On the prepared
arm B's first guesses were correct 15,024 times out of 24,576.
A's second contact alone identified M's second win in 3,176 of
4,595 guesses. The full key comparison has signed mean
$0.01998\pm0.00277$, one standard error over independent spheres,
including abstentions. Home 8 receiving from home 0 did not
resolve the key by itself on this sample.

Under the joint null the twelve keys are fair conditional on
all the receiver inputs. On an ordinary preparation reflecting
one first pair $(u,v)\mapsto(-v,-u)$ flips its sum while preserving
its difference. That sum affects neither the dynamics nor the
first guess. The journal can record it. No record hash or later
lifetime enters the prediction. The product test needs joint
independence of the keys under the null. For the weaker null of
nonpositive mean alignment across each new sphere, the additional
test uses one factor per sphere. Its log evidence is 24.62
(prepared) and −6.22 (untouched).

For fixed other settings let $\Delta$ be the difference in $Q$
between M winning and losing. The [contact argument](MONOTONE.md)
makes it zero or one. Averaging over the key gives
$E[KXQ]=E[XH\Delta]/2$. A route can respond preferentially on
some backgrounds. This is why the two legs are also tested
separately. It would be wrong to multiply their success rates.
A deliberate reply uses a supplied setting on the next comparison.
It does not follow from two unconditioned fresh directions.

## One reply at home 0, a different measurement at home 8

[Matched plan](TWIN_PLAN.md) · [Three arms](twin_view/manifest.json)
· [Witnesses](twin.json) · [Reader](twin.py) · [Checks](test_reply.py)

On 256 new L1 starts execute the original response at home 0 only,
a reflected first pair as above with the reply recomputed, and
the same reflection with the original order frozen. In all 768
settlements homes 0, 8 and 79 agree at seal. The reflection leaves
home 8's first physical readings intact. The frozen control
reproduces every contact, hand and field report to consent apart
from the reflected opening itself. Commitments can differ.

On 35 starts the changed reply altered M's incoming load at home 8.
These include all 26 consecutive odd opportunities. On 20 it also
changed the 4–8 closing reading. On 15 the incoming load changed
without a change of that closing. Six starts changed whether 8
read its hand. The common prior fields and matched detector errors
make the **difference** in closing readings equal to the change in
M's gain on 4–8. A can infer this gain from its own contact word.
Maximum error across the 256 comparisons was $4.45\times10^{-16}$
or less.

For example on 1701021 the recorded incoming load changed from
0 to 1. M gained one unit in the original and zero after reflection.
The closing went from 1.554744 to 0.554744. Home 8 read a negative
hand in the original and made no sharp read in the reflected arm.

This is a controlled response in a matched laboratory. Neither
home owns all three histories. The sum is shared with M, the
loop detector is common to all five homes and the input to B's
reply was supplied. The test establishes no private message or
two-way travel time. The [single-history test](FIELD.md) uses
ordinary openings and forecasts the next meter report without
these controls.
