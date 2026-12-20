# Can one receiver measure the interval between another home’s signals?

**With both remote launch times hidden, each receiver recovered the
other's interval on 43 of 48 fresh L0 settlements.** Both got it right
on 38 of the same spheres. Each receiver chose between **95 and 97
active writes** of the transmitter. The transmitter's first burst
could start at 4, 5 or 6. Each home used its own noisy meters and a
record of its own sends. Nobody needed the noise from a second run.

[First plan](MAIL_PLAN.md) · [First results](mail.json) ·
[New plan](INTERVAL_PLAN.md) · [New results](interval.json) ·
[Reader](interval.py) · [Independent calculation](test_interval.py)

## 1 · A reversible signal in the repair

Use [Unison Relay](../law.py). This is a controlled experiment on a
research candidate. The final law has yet to be found. Use the
[reciprocal preparation](TWO_WAY_PLAN.md). Home 1 is vacant and
11 double. A single change in their respective offers lets 1 take
one unit from 2, or 11 give one to 12. The usual held offers undo
that movement on the following write. The [three-step
calculation](LATE_PROOF.md) explains why the receiving meter can
still respond. The first signal by itself would be difficult to
resolve in ordinary noise.

Each transmitter makes a burst of four such moves, four writes
apart. Both transmit twice in the same history. The receivers know
the apparatus, the candidate law, the local origin reference
$\pi/(6\ln3)$ per active write and the set of allowed send times.
Their two messages, opening noises and detector draws use separate
random streams for each sphere, with independent message choices
at the two homes. There is a hidden six-edge source with $q=-1,0,1$
in rotation. Every actual gain through 164 is checked against the
program **after decoding**. No contact is held after 164.

Both the [first 48](mail_runs.py) and the [second 48](interval_runs.py)
ran from the opening through release and settlement. They used
8,350 and 8,204 active writes respectively. All 20 deliveries per
sphere agree with their opposite-order replay. The scored interval
lies inside each settled record. The held apparatus, full turns at
the opening and choice of transmission times are experimental inputs.

## 2a · One observer’s prediction

The [version writer](../../unison/versions.py) records the two
offers and close at each of a home's three contacts, the three
incident loop readings, the local contact words and the detector
sign. The decoder uses just these parts of that home's copy.

* Its own three words per write give its **own** transmission times.
  Summing the three load changes suffices. No peer identities enter
  this sum.
* The six imaginary loop readings and three electric closes at the
  home come from writes 5–164. The other three readings are the
  midpoints of its two offers at each contact on writes 6–165.
  A midpoint measures the preceding close with new noise.

These 12 channels per sample exclude signs, order, sphere identifier,
eventual duration, remote journal, hidden source and seeds. Each
measured channel has error variance 3 in this preparation. The
offer swaps leave the midpoint unchanged. The chart, noise scale and
the calibrated response equation are supplied. The [first
reader](mail.py) computes candidate means from the exact central
recurrence. The six-edge gradient has zero circulation and is absent
on all six local contacts, so every candidate prediction is the
same for all three source settings. The measurements being predicted
all come from actual settlements.

For a proposed pair of remote burst times, the score is minus the
sum of squared local residuals divided by six. The independent
[second reader](test_mail.py) rebuilds the ring chart, reads only
the local words and meters, evolves the second-order ring equation
and tracks only three edge means. This provides a check on which
data actually matter. It reproduces all 96 decisions in each panel.

### First panel, known windows

In the first experiment the two starts at each site are 5 or 6,
then 101 or 102, with independent equal chances. Decode the remote
pair by the largest of four scores. The planned one-sided threshold
was 0.005 at each site. The last column is the chance tail for
recovering both choices under independent fair hidden labels.

| Receiver | First bit using 16 samples | First bit using 64 | Both bits using 160 | Tail at 1/4 |
|---|---:|---:|---:|---:|
| 1 | 26/48 | 36/48 | 41/48 | $2.15\times10^{-18}$ |
| 11 | 32/48 | 38/48 | 33/48 | $2.32\times10^{-10}$ |

Both decoded both bits in 29 of 48. At the pre-arrival comparison
the two forecasts are identical. Always choosing the first label
on ties gives 27 and 32 apparent successes without information.
Once the messages are revealed, the joint nonlinear prediction gains
10.32 and 11.54 log units over a linearized kick. The gains over
adding two separate nonlinear responses are only 2.35 and 2.39.
These comparisons give little evidence for distinguishing interaction
from superposition on this panel.

Allow an unknown shift of the remote schedule by one write either
way. Two early pulses with a +1 shift exactly match two late pulses
with no shift. Requiring **both** the true bits and true offset to
be the unique maximum now succeeds just 21 and 12 times. This
motivated a separate test of the interval.

### Second panel, randomized starts

Each station now draws its own start uniformly from 4, 5 and 6,
then its own interval uniformly from 95 and 97. These are fresh
histories. For each proposed interval average the likelihood over
the three possible remote starts before choosing. Apply the same
rule in both directions. On the first 64 samples both likelihoods
are exactly equal on all 96 comparisons. The second burst resolves
the difference.

| Receiver | Correct at q = −1 / 0 / +1, of 16 each | Total | Chance tail at 1/2 | Start alone |
|---|---|---:|---:|---:|
| 1 | 12 / 16 / 15 | 43/48 | $6.84\times10^{-9}$ | 43/48 |
| 11 | 15 / 12 / 16 | 43/48 | $6.84\times10^{-9}$ | 41/48 |

The 95-write option occurred 25 and 27 times respectively.
These binomial tails apply to independent trials within one
direction under a hidden fair choice with no readable effect.
Do not multiply the tails across receivers. They share a sphere.

## 2b · Test the interval against the other journal

After freezing the choices, take each remote duration from its
actual words. Predict the local waveform with that duration. For
each alternative again average over the unknown start. These
are summed log likelihood advantages for the recorded duration.

| Receiver and source | One write shorter | One longer | Always 96 |
|---|---:|---:|---:|
| 1, blank (16) | 20.98 | 12.50 | 14.91 |
| 1, either sign (32) | 50.58 | 17.68 | 37.07 |
| 11, blank (16) | 18.90 | 17.46 | 13.59 |
| 11, either sign (32) | 55.20 | 16.58 | 38.82 |

A one-write displacement of the entire second burst at fixed
cadence makes the predictions worse on each group. This is a
comparison of code timing. The receivers have a narrow known
launch window and an assumed response per write. They have no
independent conversion from local writes to proper seconds. The
second-burst translations leave pulse widths, the first burst and
propagation unchanged. A gravitational clock comparison must
predict those too. See the [conditions on a shared
rate](DELAY.md) and the [transported hand](CLOCK.md).
