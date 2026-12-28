# A clock for each neighbour, or one for the whole station?

**Two neighbours can date their receipts consistently. Four stations
on one complete Level 2 sphere cannot do so with one fixed counting
rule each in the class below.** Fourteen ordinary tickets suffice to
check the obstruction. The default opening gives a second witness on
five stations. Neither experiment requires a flight, a grant after
the opening or a new signal.

These are measurements (2a) and comparisons (2b) on level-indexed
repair v0.1. The final law remains open. As in the
[flight comparison](../README.md), the question is what dates the
records permit. Here we allow arbitrary positive delays, independent
origins and a full unit of uncertainty on each clock. Nothing requires
physical proper times at different stations to have constant relative
rates.

## 2a · Cover the foreign clock marks

Choose neighbouring stations A and B. Use the [ordinary rule](../../../../../RULE.md).
At each receipt at A, read the following counts from A's book.

- $d$ counts earlier issues. Let $k$ be the position of the first payment
  to B in the cyclic list, starting at one. Put $s=d+3-k$. Then
  $\lfloor s/3\rfloor$ counts earlier issues to B.
- $m$ counts receipts from B through the current one.
- $r$ counts earlier receipts in the present intake, the uninterrupted
  block since the last issue. It can be zero, one or two.

Use the date $z=(s+r+3m)/2$. The next receipt in an intake increases
$r$. Before a new intake, every receipt in the old one has funded a
payment. Thus $s+r$ increases strictly across receipts as well. This
choice of counter is an instrument. The factor three comes from the
three payment doors.

Let $x$ be a receipt at A that can reach receipt $y$ at B by local
succession and matched payments. Then

$$
s_A(x)+r_A(x) \le 3m_B(y)+1,\qquad
3m_A(x) \le s_B(y).
$$

For the second inequality, B has already issued everything A received
from B by $x$. For the first, let $m=m_B(y)$. If $s_A(x)<3m$, use
$r_A(x)\le 2$. Otherwise, A pays at least the size of its intake at
the first opportunity. If one of its first $r_A(x)+1$ payments then
brings the adjusted issue count to $3(m+1)$ or beyond, a direct
payment numbered $m+1$ has already reached B by $y$. Indeed every
earlier issue to B has arrived, and a route starting at that opportunity
through a different neighbour needs further transfers to reach B.
This contradicts the definition of $m$. The argument uses the two
lanes and the three distinct doors.

Adding gives $z_A(x)\le z_B(y)+1/2$. Exchange A and B for the reverse
direction. Consequently the two clocks admit strictly ordered dates
within windows of width one centred on their readings. To see this,
take the greatest lower endpoint among an event and its predecessors.
These values are nondecreasing. All are at least half a unit below
the corresponding upper endpoints. Increase them by arbitrarily small
positive amounts in a linear extension of the finite order. Equality
of two proposed dates therefore causes no difficulty.

### What can the two compact books predict?

The native readers retain the latest credit markings that reached them
from the other station. Cover both strips of marks. Given $y$, count
A's receipts satisfying $s_A<3m_B(y)$. Each precedes the last direct
payment that B has received. This count bounds the hidden mark from
below. Count A's receipts satisfying both displayed inequalities for
the upper bound. Zero denotes no known receipt yet. The difference
between the bounds is at most two. Only the two possible integer values
$3m_B(y)$ and $3m_B(y)+1$ for the strictly increasing $s_A+r_A$
can add receipts to the lower count.

We developed the counter on other openings. On each fresh opening
enrol observer 0 with each of its three neighbours in turn. Use
placement one and the profiles below on complete Levels 0 through 4
and the bounded Level 202 patch. All three enrollments must reproduce
the identical full payment tape. We compare the books after settlement.

| Seed | Initial stock | Receiving priority |
| ---: | ---: | --- |
| 3001 | 2 | Reversed |
| 3002 | 4 | Ordinary |
| 3003 | 5 | Reversed |

Across 54 pairs the bound covers all 162,748 marks. It gives **69,280
exact readings**, 51,163 with two possibilities and 42,305 with three.
The mark exceeds the direct lower bound 2,224 times. The measurements
share histories. They do not give independent samples of a population.

## 2b · Why one station needs a further idea

Can a station use the same calibration with every partner? Let each
station independently choose any nonnegative weights on ten counts.
At a receipt the vector $F$ contains

1. the three issue counts by door,
2. the three receipt counts by payer slot,
3. the number of intakes begun,
4. the three issue counts after advancing the cyclic list by $r$
   positions to include already funded work.

The date is $o+p\cdot F$ with free origin $o$. Define one unit
$P$ as the intake weight plus one third of the sum of the other nine
weights. Require $P>0$. Thus counting one per receipt, one per intake,
or using the paired clock above each has unit one. In the paired clock
use weight $1/2$ on each advanced issue count and $3/2$ on receipts
from the chosen neighbour. Absorb the starting phase in the origin.

Permit each receipt a separate error of up to $P/2$ in either direction.
This normalization is part of the test. Suppose a payment from A to B
is issued after A's credit $i$ and arrives at B's credit $j$. For any
strict dating of the observations in a common order we need

$$
o_A+p_A\cdot F_A(i)-o_B-p_B\cdot F_B(j) < (P_A+P_B)/2 .
$$

Even non-strict order would suffice for the contradiction below.
Use the [integer multipliers](weights.json). Each row gives the payer,
receiver, ordinal on that contact and multiplier. Locate both ends in
the books and check their labels. The following two sums are separate.

| Complete Level 2 opening | Stations on the path | Tickets | Smallest remaining coefficient |
| --- | --- | ---: | ---: |
| Default, seed 1477, stock 4, ordinary priority | 96, 33, 0, 65, 70 | 22 | 1,502 |
| Seed 3003, stock 5, reversed priority | 38, 33, 0, 65 | 14 | 332 |

Move the right side to the left and multiply by six. Each ticket
contributes $6F_A$ at its payer and $-6F_B$ at its receiver. Subtract
one from each coefficient at both ends, subtracting three instead
on the intake coefficient. Multiply by the listed positive integer
and sum. **All origins cancel and every coefficient is positive.**
At least one weight must be positive, contradicting the required
inequality. Linear optimization located the comparisons after
inspection. The [verification](read.py) uses only integer arithmetic.

The pair construction can change its direct door with the partner.
The contradiction requires one choice at each station throughout.
It leaves open clocks using more of the delivered history, variable
relative rates and other uncertainty budgets. Neither result equates
a transfer with elapsed proper time or measures mass.

## Replay

From this directory the first command checks the [records](books.json.gz)
using only the Python standard library. The second uses the native law
environment to repeat every settlement. It checks both Level 2
witnesses with the [independent scalar service](../../../../../reference.py).
The archive identifies each station by address and includes the
settlement fingerprints. [Acquisition](acquire.py)

```sh
python3 -IBS read.py
python3 -IB acquire.py
```
