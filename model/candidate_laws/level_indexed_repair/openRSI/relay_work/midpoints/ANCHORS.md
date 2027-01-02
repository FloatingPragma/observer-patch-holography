# How many local intervals would fix the common clock?

**2b · level-indexed repair v0.1 · complete Levels 0 and 1.** Suppose the first K groups carry [common elapsed midpoint intervals](TIME.md). Ask for every successive midpoint gap in a given unit. One measurement returns the elapsed time between **two specific entries in one local book**. The entries may be issues, receipts or one of each. The unknown dates must respect local order, allowing ties. No uniformity of a local oscillator is assumed.

| Groups K | Independent midpoint gaps | Minimum individual interval readings sufficient in the worst case |
|---:|---:|---:|
| 4 | 3 | 6 |
| 7 | 6 | 12 |

These are requirements on an additional instrument. The existing credit and issue counts have no demonstrated conversion to that unit. The final law remains open.

## Sufficiency

At 0 choose one working neighbour. For each adjacent pair of groups measure the gap between the two issues to that neighbour and the gap between the two receipts from it. Half their sum is the midpoint gap at 0. Under the timing hypotheses it predicts that gap at every other station. This uses $2K-2$ measurements. The arithmetic requires an interval scale in which the midpoint relation holds.

## Necessity even with known travel times

It is enough to exhibit an allowed family of dates that defeats any smaller collection of interval measurements. Give every working transfer on the **whole settled run** duration one in the chosen unit. In each half-service put all its issues at $5i$ and all its receipts at $5i+1$, with $i$ the index of the half-service. This is a witness for possible dates. No observer uses the index. Moving all dates of any selected half-services later by one unit preserves every local order, every matched duration, all labels and the whole response. It preserves the common midpoint property too.

Represent each half-service by a vertex. Draw an undirected edge for each extra measured interval between the vertices containing its endpoints. Translating a connected component as a unit preserves all the extra readings. Each of the K groups uses two different vertices, one per direction of the exchange. Its midpoint changes by half the number of these two vertices in the moved component.

Thus any component meeting the selected $2K$ vertices must contain the same number from **every** group. Otherwise some adjacent midpoint gap changes. Each such component must contain at least one vertex per group, so at most two such components can exist. To connect $2K$ selected vertices into at most two components takes at least $2K-2$ edges. Later vertices used as intermediaries only increase that cost. The argument includes mixed intervals, intervals crossing several groups and adaptive choices. Run the measurement procedure on the first witness. On moving a component all those answers stay the same, so the procedure makes the same choices.

The [check](anchors.py) exhibits the remaining ambiguity after any single deletion from two minimal schedules. One schedule uses issues and receipts separately. The other crosses from issues to receipts and back. It also checks a later reference shared by two endpoints.

If the instrument reports the **average of two intervals** as one reading, the cost changes. One such reading per gap suffices. A calibrated oscillator, a known turnaround law or clock data fixing more than one difference per reading would change the problem as well. This result counts individual intervals within the specified timing class. It does not exclude other ways of measuring proper time.
