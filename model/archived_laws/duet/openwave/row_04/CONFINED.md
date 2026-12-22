# A vacancy and a double that keep returning

**2a · Observation.** Home 1 sees the vacancy from 0 arrive and
return infinitely often, almost surely. Homes 4 and 6 see that
same vacancy. Homes 12, 14 and 18 see the double from 13. Each
can recover the visiting hand's block from its own clock. Move
the opening double from 13 to 2 at the same budget and both
deviations disappear almost surely.

[Program](confined.py) · [Receipt](confined.json) · [Duet](../../SPEC.md).
Run `python -m model.candidate_laws.duet.openwave.row_04.confined`
from the repository root. This is a finite calculation of possible
records and their probabilities. No trajectories were sampled.

## 1 · Why distance makes the difference

On L0 start with single loads except at the two specified homes.
The edge readings are zero. Give each home reserve 3 and give
0 and 1 one extra half each. Release under the full lottery.
All hands are allowed in the motion argument.

Before the first strict cancellation the two deviations cost two
work units. The two spare halves together pay for at most one
unit of squared edge readings. With blank edges, directed reserve
transfers can move the halves to any two homes, including the
same home twice. A move of either sign needs one half at each
end. Both halves are spent on the edge. The possibilities are

| Record | Configurations | Possible change before cancellation |
| --- | ---: | --- |
| Both signs home, blank edges | 210 | Pay a neighbour or move one sign one step |
| One sign away, one edge of magnitude 1 | 6 | Retrace the step, refunding a half at each end |

In the second row every other new edge costs more than the available
reserve. No face can release work at a contrast of at most one. A
strict comparison, if available, can pay for itself out of the
load cost. These statements and the table start from the opening
and are preserved under each allowed comparison.

The checker enumerates the 210 placements and all six excursions,
including the affordability of both odd alternatives. It verifies
1,212 directed changes within these records, every one reversible.
It checks all load settings during each excursion. Waits, empty
donors, stable faces and unchanged loads leave this accounting
intact. The hands can still change. No assumption of a Markov
chain on these 216 records is needed.

* **0 and 13.** These homes are five contacts apart. At separation
  four or five there is no strict exit. From any record each
  specified excursion is reachable within ten changes.
* **0 and 2.** These homes are two contacts apart. Either sign can
  visit 1 and cancel with the other sign. Every record has a path
  to cancellation within eleven changes. This agrees with the
  [minimum budget](../CUT.md) of distance minus one.

Every step on these paths uses a reserve or load offer of weight
at least $1/600$. Before cancellation every price is at most 4.
Both ready answers thus have joint probability at least $e^{-1/2}$
whatever the past turns. All subsequent work and phase outcomes
are included. Hence each required step has conditional probability
above $1/1200$. Repeated blocks of eleven proposals give almost
sure cancellation in the close case. In the far case the same
argument gives a visit to any specified excursion, then a return
and another visit, indefinitely. If already on that excursion,
first retrace and then repeat it. The proposal count bounds
probability and supplies no elapsed time.

## How long does the visit last on the receiver's record?

In the far case, once the visit begins, only the reverse crossing
can change either load. A proposal touches the receiver with
probability $11/80$. The reversing setting has probability $13/1200$.
While the sign is away both prices stay at 3. Thus at each question
of that receiver, including waits, the probability of return lies in

$$
\frac{13}{165}\left[e^{-3/8},e^{-(3-\gamma)/8}\right]
=[0.05415\ldots,0.07511\ldots].
$$

If the bounds are $l,u$, the probability of remaining through
$k$ further questions lies between $(1-u)^k$ and $(1-l)^k$.
The result uses the receiver's question count, including questions
without a ready tick.

## Does the visiting hand carry a lasting distinction?

Prepare the vacancy hand in the upper doublet D and the double
hand in the lower triplet T. Repeat with the roles reversed.
The executable checks examples with $e_3$ and $e_0$ respectively
and the ordinary opening ray elsewhere. In an odd move the hands
trade places. Only the hand arriving as a single gets the sharp
readout. The sign's own hand experiences readiness filters,
block-preserving turns and link phases. This holds on the return
as well. No strict operation can intervene at this separation.

After any chosen local deadline take **the first question after
each arrival**, with the sign still present on input. The incoming
reserve is always 3. Keep the answer even on an immediate return,
an empty payment or a wait. Take 384 successive visits of this
kind at the same receiver. Call D if at least 362 give ready.
The conditional chance of ready on D exceeds 0.976 and on T is
below 0.883. The [binomial bounds](../SECTORS.md) apply because
selection uses only the past and both classes return indefinitely.
The two error bounds are $0.000074$ for D and $0.000054$ for T.
No independence between visits is assumed. Any two receivers
of one sign can compare their calls with disagreement probability
below $0.000148$ by the union bound.

The receipt checks two positive visits per neighbour and block
with the native instrument. At home 1 the first arrival and probe
are at ticks 1 and 1, the next at 3 and 4. The first probe waits,
the second retraces. The ready probabilities on both probes are
0.976410 on D and 0.829029 on this T branch. The error bounds use
all outcomes and routes, independently of those examples.

**2b · Agreement and scope.** The two endpoints match each move
by its address, occurrence and signed origin and destination loads,
keeping their own ticks. All finite prefixes admit the
[previous-version delivery comparison](../HISTORIES.md). The
far pair keeps both load signs present, so the usual test for
completion of load repair never fires. This is a control on a
balanced, low-reserve opening with continuing proposals. Each sign
stays within one contact of its opening. The calculation supplies
neither free travel over the sphere nor an energy of binding,
electric charge or calibrated spatial scale.
