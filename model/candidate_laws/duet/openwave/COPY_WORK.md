# Can two separate returns predict the work of both signs?

**Observers 0 and 13 can recover their original signs five contacts
apart and pay zero or forty units for two circuits that cost ten
each in isolation.** The second clock distinguishes those outcomes.

[Calculation](copy_work.py) · [Receipt](copy_work.json) ·
[Work scale](PAIR_ENERGY.md) · [Persistent sign](row_04/MOBILE.md).

The [directional test](RING_GATE.md) holds the prices, clock
counts and every squared edge reading fixed. It also proves
recurrence of the blank opening ledger with two like signs.

From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.copy_work
~~~

## 2a · What observer 13 can test

Use the [ordinary mobile preparation](row_04/MOBILE.md) on L0. Start
a double with the D hand $e_3$ at 0, another at 13, blank edges,
reserve 19 everywhere and the ordinary opening hands on the singles.
Repeat with each double alone and with every sign reversed. Homes
0 and 13 are at maximum contact distance. A physical length and a
rest frame have yet to be calibrated.

Trace the moving signs by their incoming and outgoing loads. Use
the free proposal lottery. Match two ready answers and the moving
choice at each encounter. On the shared ring, 0's sign goes out
through 6, makes one circuit and returns via 6. The ring is

$$6,15,5,19,9,18,8,17,7,16,6.$$

The second sign enters at 18 from 13 and leaves at 18 for 13.
Use the same direction or the reverse. In the disjoint control
use the pentagons $0,1,2,3,4,0$ and $13,14,10,11,12,13$. Record
the drop of the two participants' combined reserve at each move.
A negative debit is a refund.

Each origin now has two ready ticks. On **13's next question**
measure whether 13 ticks again, retaining waits. The calculation
sums over both replies of 12 on a reserve offer between 12 and 13.
The marginal for 13 is the same for any next offer because the
ready test precedes the joint operation.

| Matched paths | Solo sum | Joint debit | Price back at 13 | Next tick at 13 |
| --- | ---: | ---: | ---: | ---: |
| One circuit from 13 only | 10 | 10 | 14 | .490970 |
| Shared ring, opposite turns | 20 | 0 | 24 | .262797 |
| Shared ring, same turns | 20 | 40 | 4 | .917252 |
| Separate pentagons | 10 | 10 | 16.5 | .419949 |

These are conditional probabilities from the executable. Every
specified path has positive weight. For example, the receipt gives
one fully ordered witness, including detector answers, of probability
about $4.1\times10^{-82}$ for two doubles on opposite turns.
This is a lower bound on the match probability. No sample precision
or feasible waiting time follows. Reversing both signs leaves the
table unchanged.

## 2b · Compare the bills and predict the clock

Use [matched local lists](HISTORIES.md) through each participant's
last required move. On each shared home, match the visits of 0's
sign before those of 13's. Include the entries and exits in those
visits. On disjoint pentagons either ordering works. No other
question enters the selected prefixes. A cut through their ends
gives the same loads as the opening. The two prices and the sum of
the debits do not depend on the order chosen for disjoint moves.
The subsequent tick test and the face releases below are separate
continuations.

On either circuit the [load rule](../SPEC.md) charges each side
half the change in squared edge reading. The sign carries its price.
The outward and return spokes cancel. Write $x,y$ for the two
signed edge records inferred from the solo circuits. Before any
face release, the joint record is $x+y$. Relative to the solo
sum the extra debit is

$$\Delta W=2\sum_j x_j y_j.$$

In the matched order this extra bill falls on the second traversal.
The returning sign at 13 pays half. Its D hand survives every
transfer, while the other hand undergoes the sharp measurement.
With $\hat\beta$ fixed by the [neutral comparison](PAIR_ENERGY.md),
the held prediction for the clock is

$$
\frac{p_{\rm joint}}{p_{\rm solo}}
  = \exp(\hat\beta\,\Delta W/2).
$$

The three ratios for opposite, equal and disjoint paths are
.535261, 1.868246 and 1. The code tests the marginal probabilities
to $10^{-12}$. A model that ignores shared edges predicts one
in all three cases. A model that uses only the final price suffices
for this clock. It cannot establish the origin of the price without
the preceding transfer records.

## 1 · Every stable closed trail on this sphere

A trail here means the integer edge readings after the loads
return to their initial values. A trail is stable if no face can
release work while loads are held fixed. This allows later
payments and does not require the signs to stay at rest.

**Only zero and twelve oriented ten-edge circuits are possible.**
Write $D$ for the vertex incidence matrix and $C$ for the face
matrix with its columns reoriented so adjacent faces traverse
shared edges oppositely. The [law](../candidate.py) checks $DC=0$
and complementary ranks. Blank opening edges and the matched return
give $De=0$. Hence $e=Ch$ for a potential on the twelve faces.
Every edge reads a difference of adjacent potentials. Fixing one
potential to zero makes all twelve integral by connectivity.

The release test is $|(C^T C h)_i|\le 2$ at every face. The matrix
is the degree-five graph Laplacian on the dual icosahedron. For a
nonconstant potential, at a maximum each neighbour below it costs
at least one unit of contrast. Thus each maximum needs at least
three neighbours also at the maximum. The minimum set obeys the
same condition.

The finite check takes **all 4,094 nonempty proper subsets** of
the twelve faces and counts neighbours inside each subset. The
smallest qualifying size is six. As the two extrema are disjoint,
both must have size six, exhausting the sphere. There are twelve
qualifying sets of size six. For each indicator the check finds
a maximum absolute contrast of two. Thus the height gap can only
be one. For each boundary the ten occupied edges are connected
and each occupied vertex has degree two. This proves the list
without a cutoff on the initial edge readings.

Each nonzero trail costs ten. Adding any two of them gives the
following exhaustive list **before subsequent repair**.

| Joint debit | 0 | 16 | 24 | 40 |
| --- | ---: | ---: | ---: | ---: |
| Ordered pairs of signed circuits | 12 | 60 | 60 | 12 |

No pair has debit twenty. This counts mathematical sums, with
native witnesses above for the two extremes. The disjoint
pentagons have contrast five and fall outside the stable set.
Every nonzero sum has maximum contrast four and can release work.
Each successful release reduces the cost by a positive integer.
Any continuation to face stability without further load changes
therefore leaves zero or ten units. For the same forty-unit return,
the [two recorded sequences](copy_work.json) of successful face
comparisons refund **forty or thirty**. The witnesses use the native
first payee and all ready answers. They do not give the relative
frequencies of these two endings.

## OW-02 · What could fix the mass?

The [particle counting proposition](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L562)
and the [mobile test](row_04/MOBILE.md) supply persistence on this
preparation. The [rest-energy discussion](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
requires a separation of field and particle energy. Here the
measured trails explain the whole work difference. Subtracting
their work leaves zero change in the number of signs on each
circuit. This comparison cannot weigh an individual survivor.

There is a further ambiguity even if one includes the
[two-unit pair release](PAIR_ENERGY.md). Let $S$ be total signed
excess. Every native event conserves $S$. An observer inferring
an energy from these transitions alone could add any constant
$F(S)$ in each sector without changing a single price, clock or
detector prediction. For example $F(S)=\lambda S$ leaves all
neutral measurements unchanged while shifting the separate sign
energies in opposite directions. Even fixing the zero- and
one-sign sectors leaves $F(S)=\lambda S^2(S^2-1)$ indistinguishable
by these differences. It shifts the two-like-sign assignment by
$12\lambda$. This last alternative is nonlocal. Requiring an
additive local energy rules it out by assumption. Duet already
declares its ledger. The question is what the measurements force.

The [internal clock theorem](../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
takes mass and frame as inputs. A second physical use of the
511 keV anchor still needs an independent comparison. One option
is a calibrated [recoil measurement](RECOIL.md) on the persistent
sign with equal measured trail work and a specified rest frame.
A change in inferred inertia at fixed trail cost would distinguish
that account from one using the trail alone.
