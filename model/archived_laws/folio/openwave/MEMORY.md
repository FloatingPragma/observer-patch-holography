# Can a second detector follow the surplus?

**The route is recoverable. The recorded names behave like fresh draws
at each payment.** Even when two round trips can be made in either
order, only an observer who consults the past can tell the orders apart
once the unit returns. A later detector sees identical probabilities.

[256 original releases](RELEASE.md) · [Record comparisons](memory.json)
· [Reader](memory.py) · [Tests](test_followup.py)

## 2a · A name on the next payment

Use the single surplus at 0:6 and deficit at 0:10. After settlement,
observers 0 and 19 match the send and receipt by both addresses and
both local versions. Follow the recipient to its next paid visit.
Keep the full first-to-last chain, including returns. A payment is
a tick on this chain. There is no assumed duration per payment.

The successful word contains two names $a,b$ in 0 through 11.
Conditional on the route and the sequence of yes and no answers,
each affirmative name is a fresh uniform residue because the
affirmative tickets are 0 through 143. Even revealing every
difference $b-a$ modulo twelve leaves the first names independent
and uniform. A coincidence flag reveals less information.

The first name repeated **6,594 times in 79,092 consecutive pairs**.
The independent prediction is 6,591. The comparison includes visits
after the first marked tab. All 256 replays matched the original
full delivery hashes. Each adjacent pair crosses one payment.

### A control that could carry a label

Fix a map $f$ from names to names. Allow it to be unknown, many-to-one,
or a change of convention. Suppose that with probability $\rho$ the
next name equals $f(a)$ and otherwise is a new uniform draw. Keep
the original second-minus-first residues by rotating the second
names too. This preserves every coincidence, payment and clock word.

The chance of a match conditional on the whole earlier name sequence
is $(1+11\rho)/12$. Thus for a fixed true map, even overlapping
pairs give binomial counts conditional on the routes, assuming
independent trials of that channel. The best possible map scores
**7,024** by taking the largest entry in each row of the transition
table. This is an upper bound on any true map's count. At
$\rho=.0086$ the binomial probability of at most 7,024 matches is
below .00928 and decreases for higher retention. This gives a
one-sided **99% upper limit of 0.86%** in this channel family.
The calculation inverts the bound for the true map. It does not
treat an optimized map as a previously fixed test for excess matches.
A deterministic cyclic shift in the control scores every match
despite zero literal repetitions.

The calculation concerns ideal independent draws on the specified
route law. The streams replay a simulation. This limit does not
cover a changing alphabet, another detector or a collective phase.

## 1 and 2b · Which history survives a return?

Take disjoint blocks of four payments from launch. In each release
use the first complete block of the form $X,A,X,B,X$ with $A\ne B$.
The choice of block survives exchanging A and B. An earlier overlapping
window would need its own selection check.

In **90 of 256** releases such a block occurred. For each, exchange
the two successful destinations at X while keeping each holder's
mask and name sequence in its original local order. Update the
receipt versions on the two returns to X. The reader validates
both delivered copies and all local versions in each history, checks
that exchanging again restores the original pages, and compares
the continuation. These are paired counterfactual records with
positive probability under the rule. They are not extra draws.

For example, stream 202612220004 after 228 payments gives

~~~text
123 → 182 → 123 → 136 → 123 → 184
123 → 136 → 123 → 182 → 123 → 184
~~~

The two destinations at X have equal probabilities in either order.
Both histories end the block with the same balances, counts, local
versions and remaining draws under this coupling. Every later word
and destination agrees. More generally, the rule's future probability
kernel uses only balances and counts with fresh draws. Any later
setting chosen independently of the order therefore gives the same
law of all subsequent observations. With equal prior probabilities
a decoder of the order using the suffix alone succeeds half the time.
The journals of the exchanged block distinguish the alternatives.

### What a running sum could remember

The directed comparison $f(u,v)=u\log(u/v)-u+v$ uses the sender
and recipient levels $1+k/144$ before a payment. Write $x,a,b$ for
the three opening levels of the block and $h=1/144$. Subtracting
the four costs in the opposite order gives

$$
h\log(a/b)+(a-b)\log((x+2h)/(x+h)).
$$

Both terms have the same sign for unequal $a,b$. The reader found
**55 nonzero differences**. That sum can retain path dependence
although every endpoint level agrees. A [static neighbour sum](ACCOUNT.md)
on a single cut is a different question.

## Comparison with Duet

In [Duet's controlled order test](../../duet/openwave/radar/DISPLACED.md),
a later detector outside the original meeting can read a bit chosen
after the moves. That experiment supplies a preparation and a detector.
On Folio the exchanged orders are legal free trajectories, and the
proof covers every later detector using just new records under the
same service. These experiments compare memory across matched local
counts. Their preparations, settings and clock units differ. The
comparison leaves open a detector using another preparation, such
as a collective excitation that changes payment counts. It provides
no rotation or exchange phase for OW-06 or OW-07.
