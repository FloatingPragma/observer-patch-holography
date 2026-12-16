# What pays for a charge on a fixed fork?

[Results](README.md) · [Four seats](fork.py) · [Several forks](spine.py) ·
[Tests](test_fixed_fork.py) · [Scalar checks](FixedFork.lean)

## 1 · What is a fork?

Two rails A and B end in seats for one lower 5 each.
At a three-way junction connect their two outgoing links
to one incoming trunk of L links in series. A lower
carries −3 thirds. Read all fields towards the seats.
With n occupied seats on this fork each trunk link
reads 3(n−1). The two empty outgoing readings sum to
−3. Split as evenly as integers allow and call the
smaller A. This gives −2 and −1. Occupying a seat
adds three to its reading. The junction stays balanced.
The opposite end of every link has the negated reading.

Compare squared field prices divided by 108 in radians
per matched count. Multiply by six for the v4 work
convention. An increment on reading f costs

    b(f) = ((f+3)²−f²)/108.

Thus the two arms contribute −m and +m on occupation,
with m = 3/108. A vacancy in the lower arm costs +m
against its filled reference. The trunk contributes
J(n−1)² with J = 9L/108. Nothing has yet cancelled this
last term. It would change both single costs.

For the comparison fork attach two reference arms at
the other end, carrying 2−n lowers. Their first fields
are f and −3−f on empty arms. In the zero-price store
each arm continues on a second link with empty reading
−3 minus the first. The two increments cancel. One-link
sources keep the signed increments. At an endpoint or
a two-link kink with remaining outward requirement d,
attach a frozen path of total charge −d. The [wiring](../supply.py)
uses enough lowers to reach or pass that total from
above and unit colour charges for the difference.
Write d on the first link and add each stock's signed
charge for the next. These balances are
unchanged on all six two-lower words. The frozen
background is subtracted within a single preparation.
Rebuilding a store as a source has its own cost.

## How can the exchange cancel the trunk?

Use the transposition S of the two tips including all
electric writes. On a tree, swap along the unique path
and then back, omitting the last edge on return. This
exchanges endpoints and restores every intermediate
stock. The resulting fields are unique since an edge
cut fixes its field from its charges and fixed exterior.
The program verifies every reciprocal write. The
composite exchange is a term of this changed law.
Implementing a permutation by successive sharp
transpositions alone would give no continuous coupling.

Fix a neutral transfer strength σ ≥ 0. Put a phase φ
on an occupied A by a diagonal operation Z. Use two
positive interactions of equal strength G/2 with
exchanges Z S Z† and Z† S Z. Each interaction has
the form rate times identity minus rate times exchange.
Choose cos φ = −σ/G. They vanish on two identical
occupations. On the two single inputs the sum is
G I + σ X, with X interchanging A and B. These are
fixed coefficients, with no phase command during flight.
The pair of phases can realize the whole interval
[0,G]. One such term of fixed strength alone would
have fixed off-diagonal magnitude G.

The [neutral ports](INTERFACE.md) give the bound W on
all singular values of Q. Require an additive free
cost on every inventory. This requires G = J here.
Indeed with δ = J−G the costs of making a pair empty
or full above its one-lower ground are both

    √(m²+σ²) + δ.

A neutral promotion costs 2√(m²+σ²). These prices agree
with an additive spectrum exactly at δ = 0. Set L to
ceil(108 W/9) to cover the full interval guaranteed by
the neutral bound. At W = 3π/8 this gives 15 and
G = J = 1.25. Longer matched trunks give identical
free readings. This balance is imposed by the design.
The choice uses neither m nor a comparison mass. The
length bound concerns coverage of the full interval
with these unbranched links. It makes no claim about
the least cost of a different realization.

After subtracting the empty background of the arms and
J, the four sectors now have generators

    empty     0
    single    [ −m   σ ]
              [  σ   m ]
    both      0.

For the shorter control take away one trunk link, keep
G and the phases fixed. The rest cost falls to −6/108.
The singly occupied preparation is then unstable against
redistribution when different fork totals can mix. The
single-input rotation and neutral promotion stay identical.
This is also why a neutral pair energy alone would be
insufficient.

## How do many forks share a charge?

The [spine check](spine.py) connects one junction per
fork in a line. Each sends one trunk out to a seat pair.
At the last node put a two-seat zero-price store directly
on the spine. With M forks supply M+1 lowers in total.
After i pairs the rightward spine reading is minus three
times the accumulated excess above one per pair. Its
change across each node exactly cancels the outward
trunk. The store balances the final cut.

Use the [paid rule](../../../../../work/PROOF.md) only on
these connecting links. For field f keep a local level
C−f² at the unchanged unit price. After i pairs take

    C = 9 (1 + min(i, M+1−i))².

The sharp excess on either side cannot exceed its
number of pairs. During the endpoint exchange the
outward walk can change that excess by at most one.
On the return each already restored cut has either its
final or its original count, up to the one charge in
transit. Equivalently a cut of a simple path is crossed
at most once in each direction and each write changes
f by at most three. This proves sufficient credit. A
shortened reserve test traps a transient move even when
the final word would fit. At settled words the reserve
is a function of the seats. Its energy plus the spine
field is constant for every word. No reserve is attached
to the trunk or to the A,B arms.

With three forks and a store the check recovers the same
background on all 70 words after subtracting the terminal
increments and including the diagonal holding term.
It checks all 490 adjacent endpoint exchanges. On one
isolated fork the extra compensated spine link may be
contracted, since the four-seat sector has fixed total,
a unique field on that link and constant combined price.

## What does this change in v4?

The comparison uses new simultaneous whole-path terms.
The hardware degree bound does not give them a one-link
propagation speed. In the [registered control](../../../../../../dynamics.py)
keep the same electric readings, isolate the path from
reference B to B and freeze A. Its 18 links preclude
arrival at eight ordered writes. Two consecutive services
per link along the route yield .957749 at 36 writes.
The fork's eight-count response uses a different operation.
Registered contact times, clocks and preparation costs
cannot be transferred just by identifying the endpoints.
