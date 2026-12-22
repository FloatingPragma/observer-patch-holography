# Can a changing transport phase imitate a clock shift?

**Yes on one setting of the detector at 11.** Even averaging
over opposite source signs changes its probability of a plus
by 0.01517 to 0.01529, rounded to five places. A second phase
of the incoming hand separates that change from the free clock
turn. A common rate fits all three sources. On this calibrated
comparison the even change of rate per active write lies between
−0.000220 and +0.000075 in nominal units.

[Plan](PLAN.md) · [Acquisition](runs.py) · [Receipts](receipts.json)
and [delivered records](deliveries.npz) · [Reader](read.py) ·
[Results](read.json) · [Lean calculation](Pair.lean) ·
[Independent checks](test_invariant.py)

## 1 · Same initial cost, different circulation

Use the [six-edge experiment](../PLAN.md) on the smallest
sphere with pulse −1. Of the two possible exits for the double
at 11, enable only the move to 16 at a chosen gate. The hand
that 16 has carried since its opening moves the other way.
It gives its first sign at 11. Both homes count
$\pi/(6\ln3)$ per active write. Keep the order given by
[Relay](../../law.py) and use full turns at all contacts
through that gate. The other offers are held as in the original
experiment until release on write 37.

The [original source](../CLOCK.md) adds signed currents $qw$
on the boundary of eight homes. Here $q$ is −1, 0 or +1.
In a second preparation reverse only the opening loads at
12 and 13. They meet each other first. This changes $qw$
to $q(w-2e_{15})$ with $e_{15}$ the unit vector for 12–13.
In both preparations the measured first closing meters $p_q$
give

$$
\frac{(\|p_+\|^2+\|p_-\|^2)/2-\|p_0\|^2}{12}=0.5.
$$

The paired meter errors cancel. The two preparations differ
in which ring traces change. The equality is a check of the
initial electric increment under the [action calibration](../../../unison_loom/ACTION.md).
Later energy conservation and the amount of gravitating matter
have yet to be established.

We made 188 complete settlements with the registered Collider
kernel. Each took 38 active writes. The opposite legal replay
matched every run and all twenty recipients agreed in every run.
The reader checks both endpoint reports for every transfer through
write 36. These are repeated controlled trials of one opening.
The laboratory supplies the phase and bisects the detector
uniform. The bracket is a measurement across runs. An individual
observer in one run has one sign.

## 2a · Measure the clock without fitting the link phase

At 16 prepare the hand with relative phase zero or π. For each
source, phase and gate the observer at 11 supplies the sign in
each bisection. Gates 5 and 10 use six steps. Gate 9 uses
fourteen. All eighteen brackets contain the predictions. Here
are the gate 9 results for the reversed contact.

| Source | Plus probability at phase zero | At phase π | Sum |
|---|---|---|---|
| −1 | 0.185363 to 0.185425 | 0.614562 to 0.614625 | 0.799926 to 0.800049 |
| 0 | 0.095336 to 0.095398 | 0.704650 to 0.704712 | 0.799987 to 0.800110 |
| +1 | 0.035766 to 0.035828 | 0.764160 to 0.764222 | 0.799926 to 0.800049 |

With the original cut both signs of the charged source give
the neutral brackets. With the reversal, the registered field
step predicts the change of the first column. In the notation
of the [belt hand calculation](../CLOCK.md), the link angle on
11–16 at gate 9 is 0.467292, 0.085721 or −0.296316. We obtain
these values from the first recorded gains and the ring
incidence. The positive shift after averaging the two polarities
is compatible with a purely electrical response.

For the clock measurement we can discard all three predicted
angles. Let $x$ be the triplet turn and let $u$ be any unit
complex number. It includes the doublet turn, analyser and
relative phase from the central link. Write $a=(5-\sqrt5)/10$
and $b=1-a$. The two probabilities are

$$
 P_0=\tfrac14|a+b e^{-ix}+u|^2,\qquad
 P_\pi=\tfrac14|a+b e^{-ix}-u|^2 .
$$

Since $ab=1/5$, the [sum](Pair.lean) is
$(4+\cos x)/5$. It is independent of the phase of $u$, even
when that phase has a part unchanged by source reversal.
This requires shared transport within each phase pair, an
accurate π setting, full turns and the stated analyser. The
independent test verifies identical recorded operations through
the gate within each pair and recalculates the probabilities
from all five amplitudes along each contact route.

## 2b · What does that bound?

Take the first turn as nominal. Allow a constant free rate
$r$ for the remaining $g-1$ turns, shared between gates for
each source. Then $x=[1+(g-1)r]\pi/6$. For $0\le r\le2$
the gate 9 sum admits branches near 0.25, 1 and 1.75.
The gate 5 sum retains only the middle branch. With a
numerical allowance of $10^{-9}$ per probability the outer
intervals are as follows.

| Rate | Lower | Upper |
|---|---:|---:|
| Either charged source | 0.999912 | 1.000060 |
| Neutral | 0.999984 | 1.000132 |
| Mean charged minus neutral | −0.000220 | 0.000075 |

The interval reader divides $[0,2]$ into dyadic cells. It discards
only cells whose image under at least one gate misses the sum
bracket enlarged by twice the allowance. It uses 128-bit interval
arithmetic and keeps surviving cells at width $2^{-20}$.
A shift of 0.001 from nominal is excluded on each source in
this calibration. An allowance of 0.001 per probability instead,
with cell width $2^{-16}$, widens the even rate interval to
[−0.005021, 0.004868] rounded out. All three rates then admit
a change of 0.001 in either direction.

The extra neutral gate at 10 gives a sum between 0.890625 and
0.921875, containing the one-extra-turn prediction of 0.9 and
excluding the gate 9 reading. This control uses actual transport
and a later read. The [tests](test_invariant.py) also check the
inversion against hypothetical one percent rate changes. Those
calculations are instrument checks only.

A different turn per write can reflect a change of duration or
of frequency. Even a perfectly constant turn per write can
coexist with a redshift relative to another observer. The missing
comparison is the elapsed time on an independent clock between
the same identified events, including the signal delay. The
[late-switch comparison](../../latency/README.md) explains why
an electric onset alone cannot supply that delay. This experiment
does not establish a physical gravitational response.

## Reproduction

From the repository root with the saved records present

~~~sh
python -B -m model.candidate_laws.unison_relay.belt.invariant.read
python -B -m pytest -q --noconftest -o consider_namespace_packages=true model/candidate_laws/unison_relay/belt/invariant
~~~

To acquire all trials again run the same module prefix ending
in **runs** with the local Collider checkout path as the argument.
The driver checks existing receipts on a repeat. From the Lean
directory check **lake env lean -DautoImplicit=false ../model/candidate_laws/unison_relay/belt/invariant/Pair.lean**.
