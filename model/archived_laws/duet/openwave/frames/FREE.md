# A polarization forecast at cancellation

**Four local tables from home 0 predict both terminal detector
probabilities on freely moving pairs.** With the same local
calibration, adding spatial parallel transport in the chart inferred
from the turn angles gives poorer predictions on 48 new releases.
The simpler account is a carried internal orientation.

[Free generator](launch.py) · [First 96](launch.json.gz) ·
[Next 48](second.json.gz) · [Forecast](forecast.py) ·
[Scores](forecast.json) · [Geometric comparison](chart.json)

## 2a · Hold the first four tables fixed

Use only the double at home 0 in the [calibration](AXES.md).
Take the baseline $C$ and one extra hold on each of the three
contacts. Call the resulting inferred rotations $H_p$ by the
recorded port $p$. A hold at the lower end with setting 1 turns
the double by $H_p$. The other setting turns it by the inverse.
At the higher end the two settings exchange roles.

Let $x$ denote the launch polarization in the three readout
coordinates and $y$ the row giving the unturned tag-4 contrast.
Column $j$ of $C$ is the response to two identical holds at port
$p_j$. Analysis row $j$ uses three holds there and the inverse
turn at the final port $f$ on 0–6. With $e_j$ a coordinate vector,

$$
x=H_{p_j}^{-2}Ce_j,\qquad
y=e_j^T H_{p_j}^{-3} H_f .
$$

All three choices agree. The detector forecast reuses the same
port and phase conventions across homes. For the accepted holds,
moves and terminal contact, let $V_i$ be the turn for the setting
at the current holder. Predict

$$
p_4=\tfrac12(1+y V_m\cdots V_1 x).
$$

Read only the sequence of settings and successful actions for the
sign, switching to the receiving home after each move. A failed
readiness or an unfunded request adds no turn. The terminal setting
is known. Neither terminal tag nor work output is used in making
the prediction. The decoder needs no microscopic hand amplitudes.

## 1 · Why unselected paths are a test

Start a sign at 0, its opposite at 13 and singles elsewhere on L0.
Alternate vacancy and double at 0. Start every hand at $e_4$,
all reserves at 8.5 and all contacts blank. Run ordinary offers
through strict cancellation and stable faces. No choices after
opening are booked. Every trial completes, and all twenty can
combine their final lists by delivery. Delivery rounds are separate
from ready ticks. The printed comparisons use no global trial time.

Before cancellation each sign stays in the upper doublet. It carries
its hand through a move while the new single left behind is read.
That single can later leave the doublet. A change in its willingness
to answer can change which paths are observed. Conditional on the
actual path, the sign's own filters and link are scalar on its
polarization. At the strict question both signs are upper, so the
joint minus has no effect on the two phase probabilities. Each
incoming hand is read at the other home.

For example on the first release, the sign from 0 made eight moves
and eleven holds. Its holders counted 50 ready replies in 71
questions through cancellation. Reader 12 saw tag 4 with predicted
probability .637687. The other sign made five moves and nine holds.
Its holders counted 39 ticks in 62 questions. Reader 17 saw tag 4
with probability .356360. These numbers refer to a simulated
observation and a forecast conditional on its preceding contacts.

## What the free sample decides

First test the sign from 0. Of 96 launches, 95 moved before
cancellation. Keep all 96. Across the sample this sign visited
all twenty homes, made 1,696 moves and 1,675 holds, and accumulated
11,189 ready ticks. The other sign made 1,661 moves and 1,648 holds.
Both sets of probabilities agree with the native instrument within
$10^{-10}$. The two observed totals are each 62 tag-4 answers.
The predictions are 59.42 ± 3.90 and 57.58 ± 3.90 respectively.

For observed bit $b$ and forecast $p$ score $(b-p)^2$, smaller
being better. The primary comparison reverses the move rotation
on going from a higher to a lower home label. This tests a rule
that undoes a turn on retracing. The other controls ignore the
prefix or reverse its order. All keep the same final setting.

| Alternative | Excess total squared error on the 0 sign | Expected excess | Conditional SD |
|---|---:|---:|---:|
| Invert descending moves | 9.42 | 12.15 | 2.58 |
| Use the last contact alone | 16.71 | 18.29 | 3.50 |
| Reverse the order before the last contact | 7.94 | 9.11 | 2.20 |

For alternative $q$ the predicted excess is $\sum(p-q)^2$ with
variance $4\sum(p-q)^2p(1-p)$ conditional on the recorded prefixes
under the internal model. The first difference exceeds the planned
three conditional standard deviations. The two signs share a path
history and are tabulated separately. These deviations describe
sampling under the internal forecast. They are not estimates of
uncertainty about the physical geometry.

## 2b · Withhold another set of releases

The [geometric alternative](CHART.md) gives each port the line of
its geodesic in the $K=3/4$ rim chart. Use the three pairs of
contacts and ports at each home, choosing the signs of the three
axes together so that all frames are proper. Reversing the common
orientation everywhere changes no link. After each local movement
turn, carry the result along the arc into the receiving frame.
Holds and the terminal destructive measurement keep their local
calibration. No spatial flight is assigned to the final detector.
The [loop comparison](CHART.md) separately cancels the common
detector basis.

To construct the axes without reading a stored direction, let
$L_a$ be a measured generator and $g_{ab}$ the measured cosine.
In orthonormal coordinates $L_a L_b+g_{ab}I=ba^T$. Acting on
$x$ therefore gives the second axis times the projection on the
first. Divide by $\sqrt{1+y L_a^2 x}$, using the largest available
denominator. This recovers all three in output coordinates up to
one common sign. The [checker](chart.py) verifies the Gram matrix,
the unit convention and inverse links.

This comparison was added after examining the first 96 trials.
Its prediction was fixed before the next 48. No parameters were
fitted to either set of terminal outcomes.

| Trials | Origin | Internal loss | Geometric loss | Difference | Conditional SD |
|---|---:|---:|---:|---:|---:|
| First 96 | 0 | 14.42 | 32.32 | 17.90 | 2.91 |
| First 96 | 13 | 15.79 | 31.92 | 16.14 | 3.15 |
| Next 48 | 0 | 9.13 | 17.93 | 8.80 | 2.11 |
| Next 48 | 13 | 6.28 | 16.09 | 9.81 | 1.90 |

As a secondary comparison, the log likelihood gain for the first
sign on the new trials is 27.69 nats for the internal model.
This result tests a specific transport and detector convention.
Other couplings of an internal orientation to geometry remain open.

## Why another preparation was needed

The [earlier archive](../free_age/README.md) tests a ground launch
using reader 1. For its **other** hand, read at 0, only two of 6,144
launches had any movement. Both gave tag 4. Reversing descending
turns actually scores better by .087 there with noise scale .198.
It is an insensitive control for motion. The [192 earlier flights](../calorimeter/flight.py)
have a guided prefix and unsteered continuation. The same calibrated
reader predicts 116.62 ± 5.44 answers at 5 against 115 observed.

The new compressed archives store a list of sign, offers and two
native audit probabilities per trial. Each offer stores kind index,
address, fair setting, readiness mask and outcome index in the
[flight dictionary](../calorimeter/flight.py), then the work and
phase answers in participant order where present. Low bit first.
The forecast checks against the native probabilities only after
constructing the predictions. The generator regenerates the first
96 and the next 48 trials separately and checks the uncompressed
bytes.
