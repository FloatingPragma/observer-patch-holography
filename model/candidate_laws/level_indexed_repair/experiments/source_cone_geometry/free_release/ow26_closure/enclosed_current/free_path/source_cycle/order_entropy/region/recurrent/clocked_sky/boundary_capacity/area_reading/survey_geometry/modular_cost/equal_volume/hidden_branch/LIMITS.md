# Which entropies fit all six work lengths?

**2a and 2b · finite trees.** There are exactly **two** values
of the pair entropy on the [measured core](README.md) for the
sampling below. One more reply count at 7 chooses between them.
Even [0 alone](local/README.md) can do it by keeping the order
of replies in a separate experiment.

Take a finite working tree with one door per edge at each end,
three doors per worker and unused exits going to the collector.
The local cycle visits each door once. Use the complete-turn ruler,
the measured labelled spokes at 0 and a cleared legal list of
last doors. Legal means no directed cycle. Grant one unit at 7,
clear before the next and give equal weight to the 10,076 entrances.
The recorded pair is the two last doors at 7 and 0 with the grant
index discarded. No prior over phases is needed.

## Exactly two branch shapes

The [mixed sections](../../MIXED.md#which-section-predicts-the-answers)
give $p_7=21/47,\ p_{33}=3/8,\ p_{65}=47/120$. A passive branch
has $p=1/(3-\sum p_i)$ over its children. By induction a finite
tree gives $1/3$ for a leaf, $[3/8,2/5)$ for one child and
$[3/7,1/2)$ for two. These intervals give bounds. There is no
value strictly between $3/8$ and $8/21$, since a single child
above $1/3$ has price at least $3/8$.

The children at 7 must sum to $16/21$. There have to be two.

* If one is a leaf, the other has price $3/7$, a fork with two leaves.
* A price of $3/8$ would require a partner of price $65/168$.
  That partner would need one child at $27/65$, in the forbidden
  gap between $2/5$ and $3/7$.
* Otherwise both prices are at least $8/21$. Both must equal this
  value. Each is a three-worker chain.

At 33 the unique child is a leaf. At 65 the unique child has
price $21/47$, so the same two shapes exhaust that choice too.
The proof works for either shape at 128 independently and any
door order. The two actual 16-home openings realize both choices
at 7.

## Why full counts follow for every legal start

Treat the edge back to the parent as another absorbing exit
when looking into a branch. If the inputs allow integer complete
turns by balance, those turns are exact. The first issue in
excess of a proposed count would need an input beyond the entire
budget of its neighbours and the grants. Thus no count exceeds
its proposal. Payments terminate within that bound. At clearance
all inputs have left. Any remaining proposed issues would form
a balanced circulation with no exits. Every worker with remaining
issues would have its proposed last arrow inside that support.
Whole turns make this its starting arrow. Following these arrows
would give an initial cycle. This proves equality. Cleared paths
preserve legality, since a worker just paid by another must pay
again before clearance.

For $n$ visits the root makes $np$ turns and each child receives
that many visits. The [integer check](ends.py) recurses to the
leaves. Thus these patterns repeat from any legal start.

| Entered from 7 | Visits | Last door after each visit, by count |
|---|---:|---|
| 0 | 268 | 120 back to 7, 75 via 33 to collection, 73 via 65 to collection |
| 2 and 4 in A | 21 each | 14 and 12 collections |
| 2 and 4 in B | 21 each | 13 and 13 collections |

The 120 issues from 0 to 33 give 45 returns and those to 65 give
47. A visit that returns causes the next issue from 7 in the
same grant. Only collection ends a grant. Collection through 0
leaves last pair $(0,33)$ or $(0,65)$. Collection through a child
leaves its name at 7 and the most recent last door at 0.

Over $21\cdot268=5628$ turns at 7, each child visits every phase
of 0 once per child phase, since the periods are coprime. A shift
by one visit if the child precedes 0 in a turn changes no count.
The table has first row $21(0,75,73)$ and child rows
$m(120,75,73)$ for collection counts $m$. These sum to 10,076.
The whole-turn argument applied to the entire tree gives precisely
these 5,628 turns from 10,076 grants and restores the starting
doors. So counting before grants or after collections agrees.

## The missing entropy

All column sums agree. Only the split of the two child rows
changes, from $14:12$ to $13:13$. For $z=1/13$ the sharp difference
in nats between the two possible entropies is

$$
H_B-H_A=\frac{26\cdot268}{10076}
\frac{(1+z)\ln(1+z)+(1-z)\ln(1-z)}{2}.
$$

The term after the weight has positive series
$\sum_{j\ge1}z^{2j}/(2j(2j-1))$. Run `python3 -IBS ends.py` to
verify both books and enclose the difference strictly between
0.002048011477 and 0.002048011478. No scalar correction depending
only on these six work lengths can make both openings saturate the
same entropy ceiling. This leaves other entropies and proper area
measured by calibrated signals open.
