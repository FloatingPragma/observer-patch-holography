# Can handling time hide a difference between two routes?

**197 and 774 each see a difference that changes with the launch.** Each compares two walks with exactly the same number of visits to each station. Fixed travel times and a fixed handling cost per visit cannot reproduce the readings. The opening words predict which exits the relays skip. Counting those skips explains every difference.

Use the [same settled books](README.md) of level-indexed repair v0.1. The final law remains open. [Walks and test plan](LOOP_PLAN.md) · [Reader](loops.py)

## 2b · A comparison that cancels fixed handling

On the original four routes, an interior station unique to an arm forces the sum of coefficients on that arm to vanish if a linear combination is to cancel arbitrary handling costs. This removes every flight time on that arm as well. To retain a comparison of flights we need a different pair of walks.

Both readers have a ring of six stations. Start at the reader and number them in the [listed order](LOOP_PLAN.md). Walk X goes once round, repeating two edges out and back. Walk Y goes five contacts out and retraces them. Each visits stations 0 through 5 respectively 1, 2, 2, 2, 2, 1 times, counting departures. The numbers of traversals of the six undirected edges differ by \((-1,1,-1,1,-1,1)\).

Ten contacts are necessary for such a pair of closed walks on the six-cycle. Equal passage counts force the differences on incident edges to sum to zero. A nonzero difference therefore alternates all the way round. Both walks visit all stations, since they visit the same ones and their union uses every edge. In each walk the six edge counts have the same parity by even degree. A walk with even counts needs at least five edges twice. If both have odd counts, their nonzero differences have magnitude at least two. Each uses every edge once and three edges at least twice more. This proves the minimum. The test also enumerates the shorter walks.

Write \(X,\bar X,Y\) for the return intervals with X taken in both directions. If each directed flight has a fixed time and every station has a fixed cost per passage, then

\[
 X+\bar X-2Y=\sum_{i=0}^5(-1)^{i+1}(f_{i,i+1}+f_{i+1,i}).
\]

Indices wrap at six. Handling cancels. The difference \(X-\bar X\) measures the sum of the forward minus reverse flight times around the ring. Both predictions must be constant across starts in one opening. The model includes all handling at the turn and allows the two directions to differ. It does not allow an extra cost specific to a turn or a particular arrival.

## 2a · What the readers find

Take the 100 starts after dispatch 120 on each of the 32 openings with both clocks. Use the same dispatch for X, its reverse and Y. Match the first available tickets at each contact. Read each return against the local pair of words.

| Reader | Starts | Nonzero alternating difference | Nonzero directional difference | Returns taking 5, 6, 7 steps |
|---|---:|---:|---:|---|
| 197 | 3,200 | 2,800 | 1,608 | 5,206, 3,590, 804 |
| 774 | 3,200 | 708 | 516 | 8,840, 760, 0 |

**Both differences vary within every opening at both readers.** This rules out the fixed additive description of the raw intervals at the stated resolution. The chains share payments. These counts describe the retained openings.

As a further check, forecast all skipped exits with just the word from 770 at 197 or from 773 at 774, the path order and the law's cycles. Use the other input alone to date the start and return. Every forecast agrees with the resulting residues modulo 21 at 197 and modulo 3 at 774. Moving the forecast one step forward spoils 6,818 and 1,288 of the 9,600 comparisons respectively. The residue modulo 3 alone cannot count whole turns. Both channels share their local dividers.

## 1 · Why the corrected experiment must give zero

In this window every ring station receives from a supplied neighbour on every visit. Its book separates successive dispatches. For any closed walk of \(2m\) contacts, let \(w_j\) count the visits skipped before the next chosen exit at contact \(j\). A payment switches lanes. Skipping an opportunity postpones the exit by one whole visit. Starting and ending at the same reader therefore costs
\[
 m+\sum_j w_j
\]
local steps. The rule counts only ordered opportunities. It gives no duration for an individual hop. It requires the complete returns and visible visits used here.

The intervening books confirm every forecast skip. Subtracting these counts leaves five steps on each walk. Omitting one recorded skip from the correction produces a nonzero alternating difference in all 3,508 triples with any skip. Both corrected differences must vanish for this design. More generally, any linear contrast cancelling arbitrary fixed station costs on closed walks also cancels their total step counts after subtracting the skips. Sum the zero coefficients at the stations to see this.

A source that changes which exits are available can change the raw returns. The test cannot distinguish geometry from an apparatus change with the same exits. A larger sample of these walks under the same counting rule cannot supply that distinction. A useful further comparison would require a reading outside this identity, for example which of two distinguishable reports a separate freely operating receiver can recover. Run `python -IBS loops.py` here to replay the comparison.
