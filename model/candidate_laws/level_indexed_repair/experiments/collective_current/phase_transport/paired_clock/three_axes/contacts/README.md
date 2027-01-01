# Can three individually economical clocks agree?

**Level-indexed repair v0.1.** A payment loop through S, C and R
puts as many as thirteen local gaps inside a return of six
operations. The three readers cannot all treat each operation
as one steady tick on maximizing paths, even with separate
rates. A [quantum speed bound](SPEED.md) gives a stronger test
with unequal durations. [Comparing their actual clock marks](MARKS.md)
also exposes where a successful count forecast breaks down.

The [receipt intervals alone](RECEIPTS.md) give a separate
test without a quantum predictor. At (1,3,4), if all three paths maximize
proper time, at least one pair of consecutive receipt gaps
differs by a factor [above 2.7165368](DRIFT.md), even with
freely varying rates. For repeating gaps the sharp
lower limit is \(1+\sqrt3\). This is the original order on
bounded Level 202. The original complete Level 5 order (2,4,6)
allows equal gaps. [Changing the intake order](RECEIPTS.md#changing-only-the-intake-order)
on the two panels reproduces both results.

The orders below come from settled books. The interpretation
as proper durations, the closed quantum predictor and its
energy remain assumptions. The final law is open.

## 2b · A comparison from four payments

Use the [train preparation](../../CIRCUIT.md), mask 31,
orientation one, decreasing priority except for the three
[specified local lists](PLAN.md). Count every operation from
one, retaining its direction and door. Each arrow between
readers matches a payment by endpoints and directed ordinal.

| Panel | S | C | R | B |
| --- | ---: | ---: | ---: | ---: |
| Complete Level 5 | 1641 | 1576 | 1646 | 2043 |
| Bounded Level 202 | 65277 | 65266 | 65278 | 65155 |

For one setting the [reader](read.py) finds

    S1 < S2 → C1 < C5 → S3 < S6 → R4 < R9 → S7.

Between operations S1 and S7 the path therefore uses 1, 4,
3 and 5 local gaps. All labels within each individual span
are distinct. Only local order and matches enter.

The full experiment puts C's first arrival from S at operation
c = 1, 2 or 3, S's reply from C at s = 3 or 4 and R's first
arrival from S at r = 4, 5 or 6. Every setting gives

    S1 < S2 → Cc < C5 → Ss < S6 → Rr < R9 → S7.

It repeats with all indices advanced together by six. Thus
one can also start at Cc and end at C(c+6), or start at Rr
and end at R(r+6). The checker verifies eight successive
paths starting at S in every setting. This covers seven
starts of the rotated paths as well. The original mask 15
without the stationary preparation breaks the proposed order
at C's first operation, which is an issue.

The sum of local gaps on the path is
\(1+(5-c)+(6-s)+(9-r)\), between 8 and 13. The minimum
occurs at (3,4,6) and the maximum at (1,3,4). Suppose each reader
assigns a fixed positive duration per operation, possibly
different at each reader. Start the path at the reader with
the shortest tick. Its own six gaps are shorter than the
path's local spans even before allowing for travel. This
contradicts the hypothesis that its own stretch maximizes
proper duration between those events. The argument does not
test the law's receipt count, which advances only on receipts.

## What unequal intervals would cost

At each reader i let \(D_i\) be the proposed local proper time
from the chosen start to the operation six places later. As in
the [two-clock comparison](../../../../../clock_enclosures/README.md),
suppose the total proper length of the local parts of the
enclosed path is at most \(G D_i\) for each of the three
starts. Maximizing paths give \(G=1\) if contact matches are
causal in that geometry and the proper times use the same
unit. This is a geometric premise. Bare precedence permits
arbitrary increasing reparametrizations and cannot supply it.

Use a separate autonomous predictor with constant mean energy
above its lower bound \(E_i\) at each reader. Require certain
direction and door answers as in the [speed proof](SPEED.md).
Write \(f(n)=(n-1)^2/(2n)\). Each enclosed path then requires

$$
 G D_i \ \ge\ h\left(
 \frac{f(2)+f(7-s)}{E_S}+
 \frac{f(6-c)}{E_C}+\frac{f(10-r)}{E_R}\right).
$$

Each cyclic start uses the same numbers of distinct labels,
sometimes in the next copy. **No equality of successive
durations or return of the predictor's state is needed.**
Take i with largest energy in the common units. Then

$$
 G\max_i (E_iD_i/h) \ \ge\
 f(2)+f(7-s)+f(6-c)+f(10-r).
$$

The right side ranges from 65/24 to 607/120, the latter
for the displayed thirteen-gap path. The estimate allows
zero proper length on a signal leg. If positive slack is
established the corresponding inequality becomes strict.

For comparison, one six-label cycle in isolation can use
\(E D/h=5/2\) by visiting six Fourier positions in order at
equal intervals. This is optimal for a repeating six-gap
clock with every cyclic shift of the six labels present.
Add the six bounds for five-gap spans starting at successive
positions. Each gap contributes five times, giving
\(5 E D/h\ge6 f(6)\). Even the smallest joint bound exceeds
5/2 at G = 1. The energy comparison concerns a proposed
mechanism for the records. It does not measure a particle.

## 2a · Resolving a tie at B with actual issues

The [receipt test](../BETWEEN.md) left equal gaps and gaps
in ratio 1, 2, 1 tied in minimum energy. On its word 1111
the sign alone costs h/L in either case, with L the duration
of three credits. Now ask for the direction and door at
**every operation**. Use bounded 202, the original decreasing
priority, masks 15 and 31. B repeats six different answers.
Between receipts three and four B issues through all three
doors. The two bounding receipts have different payers, so
the five answers are distinct. Their dates inside the gap
are unrestricted.

| Gaps starting at receipt three | Span of the five answers | Required EL/h | Achievable EL/h |
| --- | ---: | ---: | ---: |
| 1, 1, 1 | L/3 | ≥ 24/5 | 11/2 |
| 1, 2, 1 | L/4 | ≥ 32/5 | 15/2 |

The lower bounds divide \(f(5)=8/5\) by the span fraction.
For the constructions split L into 12 or 16 steps. Give the
four intervals from receipt three through four one step each.
Starting at **receipt one**, the six operation intervals are
4,4,1,1,1,1 or 8,4,1,1,1,1 steps. Use the uniform Fourier
clock on that many steps with one period L and label the
sampled positions by the answers in B's book. The two
**minima** are separated because \(11/2<32/5\). The upper
bounds need not themselves be optimal.

The distinction survives [occasional wrong answers](SPEED.md#five-different-answers-with-occasional-errors).
Allow failure probability at most 1/160000 at each of the
five dates. The short gap still costs more than 7/5 in units
of h/E. Over L/4 this requires EL/h above 5.6. Even if the
gap lasts up to 14L/55, the cost exceeds 5.5. The equal-gap
construction at 5.5 remains exact. These are tolerances for
testing a proposed clock. We have no measured failure rate
or independent duration for that gap.

The [date check](timing.py) fits both choices separately
to every retained local order, matched payment and positive
report in the 85 books on each preparation. It supplies
integer dates only as witnesses. The books do not choose a
budget. An independent upper bound of 6 in these units would
exclude the second timing under the stated assumptions.
Putting the long interval over the issues changes the test.
In fact equal **operation** spacing would give receipt
gaps 4, 1, 1 from receipt three.

## Replay

Run `python -IBS read.py`, `python -IBS timing.py` and
`python -IB speed.py` with python-flint for the last command.
The [mark comparison](MARKS.md) includes native replay commands
and the archive digests.
