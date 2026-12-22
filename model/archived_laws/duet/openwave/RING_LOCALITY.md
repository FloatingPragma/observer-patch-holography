# How far can the ring's link phase be read?

**Changing only the ring's central phase factors gives a signal
from 3–4 at observer 0 even with the original receiver's answer
hidden. No detector outside the five-home ring can detect that
change through subsequent native measurements.** This distinction
holds on the [recurring 3,10 opening](REPEATED_RELEASE.md). The phase
test keeps the signed edges and the entire pricing rule unchanged.
The [payments](SPLIT_RELEASE.md) can go farther.

[Calculation](ring_locality.py) · [Receipt](ring_locality.json) ·
[Duet](../SPEC.md) · [Remaining pair](REMAINING_PAIR.md).
Run `python -B -m model.candidate_laws.duet.openwave.ring_locality`
from the repository root.

## 2a · Hide the middle detector

Use vacancies 0 and 3, doubles 1 and 10, singles elsewhere, blank
edges, all hands $e_4$, and reserves 3 except 3 and 4 at 3.5.
Match each ring member's consecutive questions from opening through
its last listed event. Every participant in each listed event is
ready. The ordinary lottery supplies these questions.

1. Match a strict 0–1 repair with setting 0. Keep work 3 and phase
   4 at each end. Match a stable comparison of face 0 with setting 0.
2. Move the vacancy 3 to 4. Keep work 3 on the displaced single
   at 3 and record its phase tag $x$ on 3's second tick.
   Return the vacancy to 3. The same single crosses to 4 on a
   seam reading $+1$. **Hide both detector answers at 4.**
3. Match half payments $4\to3$, $0\to1$, $1\to2$.
   Move the vacancy $3\to2\to1\to0$, keeping work 3 and phase
   4 on each newly received single. The single of step 2 remains
   at 4.
4. Match half payments $1\to0$, $0\to4$. Move the vacancy 0 to
   4. The single at 4 reaches 0 on a blank seam. On its seventh
   tick observer 0 scores $+1$ for tag 0, $-1$ for 3 and zero
   otherwise. Sum all its final work answers.

| $x$ at 3 | Conditional mean at 0 | Remove the single's link on the return to 3 | Remove only the vacancy's link there |
|---:|---:|---:|---:|
| 0 | +.089411 | −.049057 | +.089411 |
| 3 | −.089411 | +.049057 | −.089411 |
| 4 | 0 | 0 | 0 |

The return in the headings refers to the vacancy motion in step 2.
The single goes the other way. The controls remove one central
phase factor, holding the ledger, prices and measurement operations
fixed. The program implements the inverse factor on the corresponding
input since it commutes with the turn and the readiness filter.
Hiding a detector outcome still leaves the actual sharp measurement
in place. Forgetting $x$ as well cancels the signed mean here.

**2b · Which clocks and orders matter?** At 4 the single is read
on tick 3, then sees three more ready filters before its arrival
measurement at 0, including the one for departure. The two homes
match their shared final event. The receipt lists a replay order.
Disjoint questions may be interchanged. To sum the local matches
the code takes each admissible next event, divides its proposal
probability by the probability of touching any still pending home,
and sums the continuations. Questions avoiding the pending homes
cannot change the remaining local lists. For $x=0$ the match
probability is only $1.4682\,10^{-26}$ per opening. The contrast
is a calculated possibility on selected records. It supplies no
practical sampling rate or calibrated flight time.

### Prediction using just this single

Let $B_i$ have the native phase rays at $i$ as columns, $W_l$ be
the work filters and $M_q$ the ready amplitude at price $q$.
For a propagation matrix $K$ the five by five table

$$
A_{ji}(K)_{yx}=\sum_l |(B_j^\dagger W_l K B_i)_{yx}|^2
$$

includes the relevant readiness factors. For the first crossing
use $K=L(+1)U_{34,0} M_3$ with the forward link on the single.
For the final leg use
$J=U_{04,1}^\dagger M_{3.5}M_3 M_{3.5}$.
The $U$ convention is the turn at the lower home. The joint
table of hidden $y$ at 4 and final $z$ at 0 given the match is
proportional to $A_{43}(K)_{yx} A_{04}(J)_{zy}$. Normalize over
both indices. The executable compares this prediction with the
whole native instrument including the other hands, with absolute
tolerance $10^{-14}$ and relative tolerance $10^{-12}$.

## 1 · Which hand can transmit the difference?

Now allow any supported history through the first strict repair,
arbitrary opening hands and any placement of the same spare unit.
Use the [48 openings](SECOND_MEETING.md) in which no second strict
repair is possible. Compare suffixes after that first repair,
holding the entire preceding history fixed.

**Both moving signs.** For each fully specified record follow each
sign through every hold and exchange. Its hand never reaches the
sharp analyser. That detector acts on the displaced single.
The remaining operations factor along the hands after tracking
the swaps. On either sign the product of branch operators is
$K_T\oplus zU_D$ with $U_D$ unitary. This follows from scalar
filters on the doublet D, block-preserving turns and a link
scalar on each block. Its input effect is
$K_T^\dagger K_T\oplus |z|^2 I_D$. This extends the
[one-sign argument](CARRIED_CURRENT.md) to every remaining pair.
Even complete fine records cannot see the relative T–D phase,
internal D orientation or either sign's central link phase.
T and D weights have distinct readiness responses, and phase
[within the triplet](TRANSPORT_CLOCK.md) can affect turns and timing.

**Each displaced single.** Retain the whole classical history,
readiness, work and the phase groups $\{0,3\},1,2,4$. Summing
the two fine branches of the first group preserves the block
algebra, by the [coarse-history identity](BACKREACTION.md).
All these records, including later payments and clocks, therefore
have exactly the same joint distribution with central phases removed.

There is a stronger restriction on **fine** answers. Given a
fixed history of those coarse records the single's successive
sharp measurements occur only on its own exchanges. Holding the
offers, prices and turns fixed, its branch probabilities multiply
separately from the probabilities on other hands. Duet begins with
individual rays, and conditional on both outcomes a strict repair
also leaves individual rays. A tag 0 or 3 prepares opposite
relative signs. The next exchange of that single can recover this
distinction, as in the table. Any intervening sharp tag 1, 2 or 4
prepares the same single-block ray regardless of the sign and cuts
off this dependence. Summing over unobserved tag choices on that
single leaves the full fine labels on every *other* hand unaffected.
These statements concern probabilities, including mixtures of
preparations, with the native lottery and no steering by fine labels.

## 1 · A finite bound on all later receivers

Pair each [accessible ledger](REMAINING_PAIR.md) with a home
holding one marked single. This is a way to follow the measured
handoffs, with no new physical label. If the sign moves from $i$
to $j$ and the mark was at $j$, move it to $i$. All other moves
and face releases leave the mark at its previous address. Include
all feasible allocations of reserve through the same accessibility
test. Every one of the 1,504 ledgers has 18 single positions.

For each such pair the checker constructs all forward and backward
reachable pairs and verifies they agree. These disjoint classes
restrict the possible locations of the same displaced single for
arbitrarily long continuations. Every exchange edge belongs to
just one class within its opening, and admits a written incoming
seam in some exchange. The classes can share homes.

| Homes in a class | Exchange edges | Classes across 48 openings |
|---:|---:|---:|
| 1 | 0 | 72 |
| 2 | 1 | 636 |
| 3 | 2 | 92 |
| 5 | 5 | 16 |

Each five-home class consists of exactly the edges of the releasing
face. Each opening with releases has one such class. The other
32 openings have none. These are upper bounds on where a phase
difference can be read. A given input or turn can give zero response.

On the 3,10 opening the ring class has **136 pairs of ledger and
position** over the 34 ledgers. Its homes are 0 through 4. A
different class uses 0–6 and 6–15. In the sole ledger with a
vacancy at 6, the only next change to the loads or seams returns
that vacancy to 0. The spectator single at 0 then goes to 6.
It belongs to the latter class. It cannot have carried an earlier
ring tag into that exchange. The other thirteen moving classes
each use just one edge.

Thus changing central link phases **only on ring edges** after
the first cancellation cannot affect the joint law of fresh
measurements outside the ring, even retaining all their fine
phase replies. One may also keep every shared setting, clock,
payment, seam and coarse answer inside and outside. This excludes
forwarded copies of ring fine answers and selection based on them.
An observer with the [delivered journals](HISTORIES.md) can of
course learn another observer's earlier tag. An exterior observer
can also measure a phase on its **own** active link. Changing
the edge readings themselves would change the pricing experiment.

This separates a local phase response from a claim of outward
transport by the circulating source. The outside receivers can
detect energy payments without detecting that ring phase. A
transverse wave with calibrated propagation and a massive matter
dispersion relation remain open.
