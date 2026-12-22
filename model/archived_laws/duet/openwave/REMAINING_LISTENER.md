# How can one listener tell that a pair survives?

**Observer 11 can distinguish all 48 unfinished openings from all
258 that finish.** Look for a repeated comparison with 10 at the
reserve floor. Every unfinished opening produces this reading
infinitely often almost surely. Every finished opening produces
it only finitely often. Together with [11's ready fraction](OUTSIDE_WORK.md)
the same local record distinguishes four outcomes.

[Calculation](remaining_listener.py) · [Receipt](remaining_listener.json)
· [Two-pair threshold](SECOND_MEETING.md) · [Duet](../SPEC.md).
Run `python -B -m model.candidate_laws.duet.openwave.remaining_listener`
from the repository root.

## 2a · Two bits on each local question

Start with vacancies at $0,C$, doubles at $1,D$, other loads single,
edges blank, and $C,D$ distinct and outside 0 and 1. Distribute one
unit of spare reserve in halves above the floor of 3. Allow arbitrary
opening hands. Use the full lottery with no selection on the first
meeting, subsequent moves or detector answers.

On every question at 11, including waits, keep the local ready bit.
Also mark one precisely when all of the following hold.

- Observer 11 answers ready on a load question with 10.
- The incoming loads differ by one.
- Both reserves are 3 and the shared signed seam is zero.

No answer at 10 is needed. If both are ready, the proposed motion
would need half a unit at each end. The comparison reports
insufficient reserve even for the hold setting because both choices
must be affordable.

After $n$ local questions, look for a mark among questions
$\lfloor n/2\rfloor+1$ through $n$. If present, predict a surviving
pair. Otherwise use the ready fraction over all $n$ questions and
choose the nearest of the six values in the
[finished comparison](OUTSIDE_WORK.md), retaining the corresponding
number of spare halves. This decision is **eventually correct almost
surely** on each opening.

| Eventual reading | Ordered openings |
|---|---:|
| One vacancy and one double survive | 48 |
| Both pairs gone, two transferable halves | 98 |
| Both pairs gone, four transferable halves | 106 |
| Both pairs gone, six transferable halves | 54 |

The first decision uses shared incoming readings. Readiness alone
has only been calibrated here for the last three outcomes.

### A finite record that could mislead the listener

Compare $(C,D)=(3,11)$ and $(2,11)$. Use $e_4$ at every home
and spare halves at 0 and 1. Replay the first strict repair at
0–1 and four ready load questions at 10–11 with settings 0,1,0,1.
The receipt checks the native replies. In both arms 11 marks all
four questions, with incoming loads $(1,2)$ throughout. Repeating
the same blocked questions gives identical prefixes of arbitrary
finite length with positive probability. The first opening keeps
a pair forever. The second finishes almost surely. The comparison
at 0–1 is disjoint from the four marks and its replay order is
irrelevant to them.

## 1 · A bound over all free histories

The [accessibility proof](SECOND_MEETING.md) gives a first strict
repair almost surely for all 306 openings. The other strict repair
occurs almost surely on 258 of them. All later loads are then
single, so the marks stop. The ready fraction converges to the
applicable finished reading.

For each of the 48 remaining openings the checker starts at the
blank edges and includes all reachable moves, face releases and
first strict repairs. At fixed loads and edges all distributions
of spare halves communicate by directed reserve payments. This
allows the same reduction as in the accessibility proof. No
assumption about the probabilities of the reduced histories is
needed.

With one pair left, its load cost is two of the five work units
above the reserve floors. A sufficient target for the mark is
edge cost three, blank 10–11, and exactly one of the two signs at
those endpoints. All reserves must then be at the floor. Search
backwards from these targets over the actual directed transitions,
without reversing a release in forward play. The 1,504 reachable
one-pair records, counted separately by opening, give these
shortest numbers of changes before the marking question.

| Changes | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Records | 185 | 165 | 601 | 151 | 360 | 8 | 34 |

At most six spare halves exist at any such time. Moving each
along at most five edges can fund the next required change.
Thus $B=6(30+1)+1=187$ proposals suffice for a possible sequence
to a mark, including the final question. Every reserve is at most
6. Each required setting with all participants ready has conditional
probability greater than $1/2000$ over arbitrary prior hands.
Indeed multiply the type weight divided by 60 by at least
$\exp(-6m/16)$ for $m=2$ participants on an edge or 5 on a face.
Sum all work and phase answers.

Hence, from any history with the surviving pair, the probability
of no mark over the next $r$ local questions is bounded by

$$
(1-2000^{-B})^{\lfloor r/B\rfloor}.
$$

Only one local question can occur per proposal, so the same
bound from the first $r$ proposals applies. This estimate is
far too loose for a practical deadline. For the latter halves
of successive prefixes it is summable in $n$. Apply the bound
on histories where the first repair has happened by the midpoint.
Only finitely many such windows can miss almost surely, by the
union bound on the tail of that sum. The first repair itself
takes finitely many proposals almost surely. This proves the
eventual decision without a clock for distant events.

## 2b · Other homes and a control with less information

The same six-change certificate works on 9–19, 7–16, 10–14,
8–18 and 8–17. If a home takes the same mark on **any** of its
three incident contacts, all twenty homes pass. They can compare
the paired load, seam and reserve readings at each shared question
and agree eventually on survival, without synchronizing clocks.

In contrast, each fixed home has an unfinished opening where
its own load stays single throughout the one-pair stage. For
example, 11 misses every visit for $(4,5)$, $(4,19)$ and $(8,5)$.
The joint comparison can still see a visit to 10. These readings
distinguish continued activity of the remaining opposite signs.
They do not assign identities to equal signs before the first
repair or establish a mass or a force law.
