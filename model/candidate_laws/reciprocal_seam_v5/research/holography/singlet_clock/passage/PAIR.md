# Can a measurement and a replacement transmit these two readings?

**2a · The phase survives a free release.** Home 1114 sets
a phase before release. Homes 1119 and 1117 ask about the two
signs at the other end. They can rule out a measurement of
the input followed by the preparation of a replacement, even
allowing losses. This holds for all 40 tested source settings
on the declared interface. The phase measures a sum of
electric prices. Treating it as a clock with a fixed rate per
release record fails.

[Question](PAIR_PLAN.md) · [Readout rule](PAIR_SCORING.md)
· [Shorter flights](RANGES_PLAN.md) · [Calculation](pair.py)
· [Counts](pair.json) · [Earlier counts](ranges.json)
· [Reader](witness.py) · [Checks](test_pair.py)

## What the two stations do

Use the [same Level 202 opening, names, apparatus and preparations](README.md#who-compares-which-records).
This is a fresh simulation on the registered guide. Add
1,597,150,000 to home names. Each offset uses both initial
layouts and ten delays after preparing the oscillation.
Each question uses a separate copy. The two local phase
operations are supplied instruments.

1. Choose $\phi$ uniformly from the four multiples of
   $\pi/2$ in a turn. At 1114, seat 8, multiply the lower
   alternative by $\exp(i\phi)$. Release all 18 seats with
   their sealed order. Keep the setting private until
   the final comparison.
2. On their local records 19, seats 16 and 17 can first
   hold the two leading charges together. At 1117, seat 17,
   apply an independent uniformly chosen phase $\chi$ to
   the lower alternative. Use the ordinary next contact
   between these seats. Neither phase instrument reads the
   sign. There are no earlier detector questions.
3. At count 20 score $Y=1$ for positive then lower,
   $Y=-1$ for lower then positive and zero otherwise.
   Accept either orientation. Keep the number of failures.
   After closing the records, compare both settings.
   Average $Y\exp[-i(\phi+\chi)]$ on the accepted copies
   to get the complex number $Z$.

For a control copy the departure sign before flight and
ignore the copy. For a reference, use the same source but
keep the original nine homes isolated. At seats 7 and 8
apply the second phase and final contact after their
first three counts. On other copies add one extra price
count before that operation, without exchanging on the
pair. Use a disjoint comparison on the left. It pays the
same link prices and its exchange commutes with the pair
question.

## A bound that includes failures

Consider any channel that measures the prepared input
and uses the classical result $l$ to prepare a replacement
for the receiver. It may keep shared randomness, vary the
losses and make an arbitrary measurement of the entire
input. Require the registered phase operations, independent
settings, no setting message and no shared quantum resource
bypassing the channel. The terminal apparatus accepts
exactly the two orientations. Its phase and exchange
preserve this event. These trust assumptions matter.

For a fixed $l$ the probability of the sender result is
$a_l+2\operatorname{Re}(b_l e^{i\phi})$. The phase
multiplies one projector, so there are no higher harmonics.
Positivity for every phase gives $|b_l|\le a_l/2$.
On the replacement the acceptance probability $s_l$ is
independent of $\chi$. The signed mean **before dividing
by acceptance** is $u_l+2\operatorname{Re}(v_l e^{i\chi})$.
Its magnitude is at most $s_l$ for every phase, so
$|v_l|\le s_l/2$. This uses the continuous phase law of
the two instruments, although four settings suffice to
read each coefficient.

The four choices at each end pick exactly the product
of the positive first harmonics. The triangle inequality
therefore gives

$$
 |Z|=\frac{|\sum_l b_lv_l|}{\sum_l a_ls_l}
 \le \frac14.
$$

A common failure probability across settings is unnecessary.
A receiver that learns $\phi$ before closing its records,
or accepts a setting-dependent subset of the two signs,
need not obey this bound.

**Result.** At the distant pair the simultaneous lower
bounds on $|Z|$ exceed .437 at offset zero and .280 at
offset one. The copied control is consistent with zero
throughout, with upper bounds below .0045. The same
lower limit of .280 holds on all eight earlier pairs
of the [range test](ranges.py). The nearest pair shares
one seat with the sender. The last eight pairs are
disjoint from the sender. The bound concerns transmission
of a phase-sensitive response. It leaves the particle
interpretation open.

## Why the far pair carries the response

Use the [two-seat reduction](README.md#how-the-second-question-detects-a-difference).
Assign the first three prices on bond 7 to the right
calculation. After the other relevant left operations
the two orders are $(c,5)$ and $(5,c)$, with positive
name $c$. The other names can be entangled with the
two. Neither name is supplied to the reader.

Let $E=o-3$ be the field beyond the pair. For either
order the three fields across the two charged ranks
are $o-1$, $F$, $E$, with $F=o$ or $o-4$ respectively.
A swap at any earlier occupied rank preserves them.
For simultaneous first arrival the two ranks must take
all their forward opportunities in the last two rows
of the [crossing table](ARRIVAL.md#how-to-reach-the-second-station-first).
The trailing rank cannot reach the target earlier.
The leading rank has less than four counts of slack.
Missing any crossing costs four. No exchange of the
two charged ranks occurs on these histories.

For the first $m$ crossings of each rank write $a_j,b_j$
for their times, trailing and leading respectively.
Put $T=a_m$, using indices from 1. For the internal
field the number of prices is

$$
 L=T+\sum_{j=1}^m(a_j-b_j).
$$

Each intervening neutral adds one more copy of the
internal field. At entry and exit it pays half a price,
by the exact two-name move amplitude. Each of the two
exterior fields contributes a common phase because it
is independent of orientation. Their price counts are
$\sum_j(T+1/2-a_j)$ on the left and
$(9-m)T+\sum_j(b_j-1/2)$ on the right. All three counts
sum to $10T$.

Every successful move contributes a real attenuation
$g\sin(w)/w$ and a common phase besides these prices,
with $g=\pi/4$ and $w$ the [two-name rate](GUIDED.md#what-the-controls-do).
At the last pair $T=19$, $L=39$. Thus the map on
orientations is diagonal, with entries proportional to
positive magnitudes times $\exp(-39i F^2/108)$.
The calculated success probabilities on the two
orientations lie between .00000374 and .00000382,
before accounting for the probability of opposite
signs in the source. Removing the relative phase would
give squared overlap above .99998 for every accepted
orientation input by the [magnitude bound](GUIDED.md#what-the-controls-do).
No such correction enters the quoted detector counts.

The [unrestricted sector](pair.py) includes returns
and compares the complex amplitudes for each colour.
The [larger check](audit.py) keeps 20,020 sharp words.
It traces all exterior results at the chosen count and
compares every matrix entry of both populations and
their complex interference for every input on its
ten-layout domain. This tests each stopping pair,
including histories that fail to arrive. Preparation
of the oscillation and the measurement of a phase
use the same input operations as the single-home test.

## Which interval does the phase measure?

For shorter ranges close the release at $T$ on a fresh
copy and supply the same terminal two-seat instrument.
At some stops the leading rank has an opportunity to
go farther. It has to stay. There is no time for an
outward exchange and a return. In that case divide
out the relative phase of the two stay amplitudes,
calibrated from the [Collider columns](transfer.py)
at field $E$ against the spectator price.
This is a supplied response calibration. The first,
fifth and ninth ranges require no such adjustment.

| Pair ending at | Count $T$ | Counts beyond reference | Price counts beyond reference | Stay calibration |
|---|---:|---:|---:|---|
| 1115 | 4 | 1 | 3 | No |
| 1113 | 6 | 3 | 6 | Yes |
| 790 | 9 | 6 | 12 | Yes |
| 796 | 10 | 7 | 16 | Yes |
| 785 | 11 | 8 | 18 | No |
| 1106 | 14 | 11 | 22 | Yes |
| 1118 | 17 | 14 | 28 | Yes |
| 1119 | 18 | 15 | 32 | Yes |
| 1117 | 19 | 16 | 36 | No |

The reference phases $A,B$ are the arguments of $Z$
without and with the extra price count. Let $D$ be
the received phase after any stay calibration. The same
terminal contact and input interference enter all three.
The positive attenuation changes the amplitude only.
Hence $D-A=(L-3)(B-A)$ modulo a turn. In the ideal
calculation $B-A=(16-8o)/108$. The [reader](witness.py)
uses only the count estimates of these angles. For trial
integer $n$ it tests the wrapped difference against

$$
 \epsilon_D+|n-1|\epsilon_A+n\epsilon_B.
$$

On 0 through 64 the counts leave just the tabulated
integer on every trial. Omitting the stay calibration
excludes the correct answer on at least 220 of the
240 affected trials. On 0 through 1,024 at least 15
integers remain in each individual test. A single
phase reading cannot select an unbounded interval.

**A check independent of that cutoff.** At the three
uncorrected stops take the measured phases $D_1,D_5,D_9$.
A fixed origin and constant rate per release record
require $8D_1-15D_5+7D_9=0$ modulo a turn. This cancels
both the origin and the rate since the gaps are 1,8,16.
The electric prediction leaves six extra price increments.
The absolute wrapped discrepancy exceeds .3 radians
after subtracting the propagated angular errors for
every source setting. This rules out a common affine
clock on these three stops for this reader. The phase
depends on how long the two leading ranks are separated.
It does not supply an independent proper-time standard.

The [longer calibration](TURNS.md) resolves the extra turns
through 1,024 on these tests. The intermediate homes can
remove the separation contribution using their neutral
records. The remainder predicts the matched record gap.

## Sampling and replay

Each reference uses $2^{37}$ accepted preparations,
each flight $2^{41}$. The final pair yields 3.70 to
7.30 million opposite-sign replies per flight batch.
The input tables use units of $2^{-2m}10^{-10}$
per signed probability before the uniform settings,
with $m=0$ on a reference. There are 32 signed
categories and one pooled loss category. Counts and
attempts use the [grouped simulation](README.md#replay).
The cost includes rejected preparations. Some batches
represent more than $10^{17}$ attempts.

Conditional on $M$ accepted pairs, the recorded signs
and settings are independent draws from the conditional
law. The two components of a signed phase lie in
$[-1,1]$. For 480 complex means take radius
$\sqrt{4\log(4\cdot480/.01)/M}+10^{-8}$ by Hoeffding
and a union bound. This gives simultaneous coverage
of at least 99% under the simulation law. The added
allowance covers rate rounding for these hit fractions.
An observed modulus above the radius gives angular
error $\arcsin(r/|Z|)$. The calculations assume the
stated phases and independent setting choices. The
sampling limits describe the simulated instruments.

After the [other replays](README.md#replay), use the same
module prefix with the following commands.

```sh
python -m "$m.pair"
python -m "$m.witness"
python -m "$m.ranges"
```
