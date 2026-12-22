# Which electrical readings distinguish the direction of a circuit?

**An observer on an adjoining face can read the direction on a
shared edge. On every contact outside the circuit, the electric
bill for moving a sign is already fixed by the opening and local
loads.** This holds after the first cancellation in all 48 openings
where the second pair survives at one spare unit. It leaves room
for other records, including phase and waiting times, to distinguish
the journeys.

[Calculation](bridge_field.py) · [Receipt](bridge_field.json) ·
[Pair accessibility](REMAINING_PAIR.md) ·
[Interpreting two releases](REPEATED_RELEASE.md).
Run `python -B -m model.candidate_laws.duet.openwave.bridge_field`
from the repository root.

## 2a · A direction measurement at 19

Use L0 with vacancies at 0 and 3, doubles at 1 and 10, other loads
single, blank signed edges, one spare half each at 3 and 4 and all
hands initially $e_4$. Look for two consecutive releases on face
0, both paying 0. The registered orientation is $0,1,2,3,4,0$.
Each time, bracket the release by two questions on face 1
$(1,2,5,9,19)$. Observer 19 reports its four consecutive questions.
Take the signed sum on face 1 from the five incoming edge readings,
available even when everyone waits. All five loads are single and
all prices 3 at each of those four comparisons in the two examples.

| Vacancy path between payments | Signs at face 0 | Four sums at 19 | Total work spent on moves |
|---|---|---|---:|
| 0→1→2→3→4→0 | $+,+$ | $0,-1,0,-1$ | 1 |
| 4→3→2→1→0→4 | $-,-$ | $-1,0,-1,0$ | 1 |

Have 19 predict each sign as **minus the change across its
bracket**, then predict the net circuit when the signs agree.
Check both predictions against the five face 0 records. The
[release comparison](REPEATED_RELEASE.md) allows extra retraced
steps and predicts net crossings. Neither the amounts paid nor
the count of payments selects a direction.

### 2b · What the observers must match

Observers 1 and 2 take part in both faces. Match the same bracket
at each, with just the releasing question between the two readings
on their local lists. At 5, 9 and 19 require consecutive questions
within each bracket. Use the ring members' full lists to check
that no release intervened between the two selected releases.
Thus 19 can use the bracketing information without using the signs
to be predicted. Its four sums alone cannot identify what changed
the common edge.

For a release with sign $s$ on face $f$, the electric change is
$-s C_f$ in the registered orientation vector. The resulting change
in a second signed sum on $g$ is

$$
-s\, C_g^{\mathsf T} C_f .
$$

For $f=0,g=1$ the common contact is 1–2 with the same orientation.
On each releasing face the checker finds five other faces with
absolute coefficient 1, and six with zero. The nonzero signal
uses a shared edge. No other face can release from it on these
openings. At both sides of a release **every edge outside the
ring is blank**, since the three aligned unit entries on the
ring exhaust the incoming squared cost of three.

## 2a · A funded comparison disjoint from the ring

After the second payment in each example, pass both halves, one
at a time, along 0→6→15→10. Send one on to 11. Observers 10 and
11 have had no earlier questions before these receipts. Match a
load offer moving the double from 10 to 11, followed by the
reverse offer. Neither endpoint belongs to face 0. Their prices
after successive questions, starting from 3, are identical across
the two histories.

| Observer | Prices after local questions |
|---|---|
| 10 | 3.5, 4, 3.5, 3, 3.5 |
| 11 | 3.5, 3, 3.5 |

The 10–11 label reads $0,-1,0$ before, between and after the
motions. The outgoing move costs one and the return refunds one.
Both are live comparisons. The computed probabilities that both
answer ready are 0.8956140098 on the first offer and 0.9533761508
on the second given the selected first record. At **each** offer
all 18 probabilities agree between histories within $2\times10^{-12}$
absolute or $10^{-11}$ relative tolerance. This includes three
ways to wait and the three work by five phase readings following
two ready answers. The receipt lists each detector index and its
conditional probability, including zeros.

These are positive branches of the free offers. The calculation
replays the [two incoming cases](split_release.py), keeps the hands,
routes funding on face 0 for each paid step, and waits at all
four face 1 comparisons. For each other question it takes all
ready and a positive detector result where needed. Agreement of
the two local distributions here follows from the matched local
histories and identical preparations. The histories can themselves
have different probabilities. The calculation gives neither a
frequency of matches nor a prediction for a probe selected only
by the sign of the circuit.

### Positive control on 0–4

Take the same two incoming release examples separately, this time
with 3 as designated payee. Compare everyone ready with just 3
waiting. At 0 and 4 the answers on the face, the loads and the
prices all match between those alternatives. Next offer the moving
setting on 0–4. Its joint readiness probability is 0.9533761508
in both alternatives for each example.

* With the wait, the label is $-1$ for the vacancy at 0 or $+1$
  for the vacancy at 4. Two ready answers clear it and return a
  half to each participant.
* With payment to 3, the label is zero and moving would cost one.
  At price 3 each, even two ready answers leave the move blocked.
  The hold setting is blocked too, by the same affordability check.

The bill therefore resolves a change on the circuit even at fixed
local prices and identical readiness statistics.

## 1 · Why no other moving contact has an independent bill

Start vacant at $0,C$ and double at $1,D$, with the other homes
single and the edges blank. Allow one spare unit in any distribution
and arbitrary hands. Keep the 48 ordered openings
where a pair survives. Allow any motions before the first strict
repair. For each opening form two graphs of possible subsequent
crossings, one for each surviving sign. Include every edge on
which that sign moves in some accessible comparison. Their vertex
sets may overlap. **Their edge sets are disjoint.**

| Vacancy graph | Double graph | Openings | Cycle on face 0 | Cycle on face 5 |
|---|---|---:|---:|---:|
| Tree | Tree | 32 | 0 | 0 |
| One cycle | Tree | 8 | 4 | 4 |
| Tree | One cycle | 8 | 4 | 4 |

This is a finite proof by exhaustion using the
[complete set of motions and payments](second_meeting.py) and
[post-first components](remaining_pair.py). The 1,504 ledgers
retain opening identity. The checker verifies connectivity for
each sign, deletes each edge to test whether its endpoints
disconnect, and checks the cycle rank. The edges that survive
this deletion test with endpoints still connected are exactly
the boundary of the single releasing face when one exists.

To predict that face from the opening, let $d'$ be contact
distance with 0–1 deleted. Among the faces containing 0–1, take
one containing $C$ with $d'(C,1)\le2$ for a vacancy circuit,
or one containing $D$ with $d'(0,D)\le2$ for a double circuit.
The [release test](REMAINING_PAIR.md) gives at most one such face.
All accessible crossings recur almost surely under free offers.
In particular a same-sign pair of releases can occur in either
orientation. Funded moves alone connect the first outgoing
ledger to either incoming one, without any intervening release.

For each contact $k=(i,j)$ with $i<j$ outside that boundary,
use as reference the strict 0–1 result with signs still at $C,D$
and label $b_k=1$ on 0–1, zero elsewhere. Every ledger is reachable
from this reference by funded moves alone. An unused edge keeps
$b_k$. Otherwise $k$ is a bridge in one graph. Delete it and let
$R$ be the component containing $j$. Write $h_0,h$ for that
sign's reference and current homes, and $\eta=+1$ for the vacancy
and $-1$ for the double. Its net crossings give the label exactly,

$$
 e_k=b_k+\eta\bigl(\mathbf1_{h\in R}-\mathbf1_{h_0\in R}\bigr).
$$

A release never changes this bridge. When the sign is at an
endpoint, its side is known locally. To include even unfunded
comparisons where only the other sign is present, the checker
also groups **all** ledgers by opening, contact and ordered pair
of local loads. Each of the 2,782 groups with unequal loads
outside the cycles has just one signed label. Equal loads can
hide different trails, for example on 3–8, 10–11, 10–14 and
10–15 in the 3,10 opening. They permit no load crossing at that
comparison.

For a unit gain or loss $u$ at $i$, the electric bill is
$(e_k+u)^2-e_k^2=1+2e_ku$. A hold costs zero. With prices and
loads given, the rule also fixes the exchange of reserves, the
load contribution and the affordability of both settings. Thus
at fixed opening, contact, loads, prices, setting and readiness
answers, a different winding cannot change this off-cycle work.
The result does not require a record of who cancelled first.

### Handedness and the limit of the comparison

For consecutive releases with the same sign $s$, subtracting the
first outgoing word from the next incoming one gives $s C_f$.
The checker verifies this in all sixteen cases. Opposite signs
leave just one net unit on one ring edge. In the equal-sign case
the **direction of travel** of the vacancy is $s$ in the face
orientation, and that of the double in a double circuit is $-s$.
Globally reversing the opening loads $n\mapsto2-n$ and labels
$e\mapsto-e$ preserves the possible paths and prices with the
moving settings reversed. The signed readings reverse while
$1+2e_ku$ is unchanged. The checker tests this correspondence
on every reduced transition. It implies no equality of general
phase or waiting probabilities.

The result concerns signed work and shared flux on L0. It does
not exclude a dependence of later answers on the sequence of
turns, a timing signal, or another budget or preparation. Neither
a shared edge reading nor the refunded unit establishes a
magnetic moment, a force on a distant moving probe or a
propagating field.
