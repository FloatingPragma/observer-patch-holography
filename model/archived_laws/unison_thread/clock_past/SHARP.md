# Four measured signs test whether the ball has exactly the recorded order

**2a · 2b.** On one ordinary L3-1643001 delivery, each of three proposed orders conflicts with **exact** causal agreement on a common round shell in a spherically symmetric ball. A model allowing extra causal connections can still work. This is a retrospective extension of the [fixed-397 test](ORDER_PLAN.md). Its [results](order.json) stay unchanged. Here the four events can belong to four different homes.

[Reader](sharp.py) · [Certificates](sharp.json) · [Checks](test_sharp.py) · [Delivery](order_source.json)

## Four events in each comparison

Each entry gives **home at active write, sign**. All are actual hand readings from the same [verified packets](order.npz) compared at 397 and 440 after seal. The recorded sign value plays no role in selecting a witness. Only the occurrence of a reading matters.

| Order | P | B | Q | C | Minimum chord gap | Minimum angle gap, radians |
|---|---|---|---|---|---:|---:|
| Previous versions | 472 at 55, − | 1237 at 90, − | 1032 at 126, − | 1155 at 90, + | 0.011649 | 0.045728 |
| Contacts | 580 at 5, + | 1231 at 10, − | 811 at 18, − | 542 at 10, + | 0.295090 | 0.328727 |
| Neighbour import at opening | 1063 at 5, − | 902 at 10, − | 1061 at 15, − | 47 at 10, + | 0.341059 | 0.434417 |

In each row $P\to B\to Q$. There is no path from P to C or from C to Q. The opposite directions are impossible because these edges advance the close labels. Specifically the first reachable close at B from P and at Q from B is exactly the listed target. From P to C and from C to Q the first reachable close is one write **later** than the target. The reverse traversal gives the listed source on the first two legs and one write too early on the last two.

Previous versions advance one neighbouring link per write with waiting allowed. The contact order lets both endpoints carry all prior influences through each appointment in local slot order, even without a transfer. The enlarged order also imports every adjacent previous close before the first slot. These are candidate orders on records. Full reach is an opportunity to transmit. A missing path in one order is no measurement excluding all other forms of influence.

## Why the two shorter directions matter

Assume all four events occupy their own full angular patches on **one** spherical shell. At each comparison time the shell is available at every bearing, and waiting at a fixed bearing on it is causal. Assume spherical symmetry in the ball, with every angular direction available and no excluded paths. Physical time order across homes is free. Equal labels for B and C were a search restriction only.

For either endpoint $H=P,Q$, the direction to B spans a larger central angle from H than the direction to C for every allowed placement. A causal path to the larger separation can cover the smaller one in the same radial and temporal history. Replace its angular trace by a shortest great-circle arc at the new separation, traversed in proportion to the original accumulated angular length. The angular speed cannot increase. Spherical symmetry preserves the radial and temporal metric terms. A path through the centre can change the outgoing bearing there.

* If C occurs at or after B, contract the angular part of $P\to B$ to C's bearing at B's time, then wait on the shell. This gives $P\to C$.
* If C occurs at or before B, wait until B's time on C's bearing, then contract the angular part of $B\to Q$ from there. This gives $C\to Q$.

Either choice creates a causal pair absent from the proposed order. The contradiction needs **reflection**, meaning every metric causal pair among these events must be ordered in the chosen record relation. Requiring only that recorded influences be possible leaves the extra pair untested. Different shell depths, other angular calibrations, restrictions on propagation and more general causal orders remain open. The result measures no physical flight time, curvature or gravitational force.

## Reproduce and verify

The [selector](sharp.py) uses the [earlier geometric bounds](order.py) for every possible endpoint. For versions, a candidate endpoint H needs fewer hops to B than C and a positive geometric margin. Enumerate the corresponding admissible time gaps and require actual signs. For the two other orders use signed B and C at write 10. Starting from those closes, propagate reachable sets forwards and backwards through the appointments. For each B choose the latest signed P at each possible home that can reach B and the earliest signed Q reachable from B. Retain endpoints outside C's corresponding reach and select a positive minimum gap. This is a witness search. There is no claim of a largest possible gap. The [independent check](test_sharp.py) uses the latest legal layers from the [history audit](history.py) and a separate graph-distance calculation. The certificates use a slot-by-slot queue in both directions. They store events as **[write, home, sign]** and reachability as **[earliest reachable target, latest possible source]**.

A separate integer calculation verifies the margins. Use the [round radial chart](../../unison/round_screen/geometry.py) with unit radius. Reconstruct integer barycentric coordinates by three midpoint subdivisions, with parent Gram entries $1,1/\sqrt5,-1/\sqrt5,-1$ at parent hop distances 0 through 3. Every triangle point is a normalized convex combination of its unit vertex vectors. If their minimum mutual dot product is $m$, the combination before normalization has squared norm at least $(1+2m)/3$, since the three squared weights sum to at least $1/3$. Denote the square root by $r$.

For triangles H and B the largest vertex dot $M$ gives an upper bound $\max(M,M/(r_H r_B))$ on the normalized dot. For H and C use the smallest vertex dot $m'$ and the lower bound $\min(m',m'/(r_H r_C))$. Convert a dot $s$ to a unit chord by $\sqrt{2-2s}$. Thus for H obtain a lower chord $L$ to B and upper chord $U$ to C. The angular gap is at least $(L-U)/\sqrt{1-U^2/4}$ since the derivative of $2\arcsin(x/2)$ increases. All divisions and square roots for these certificates use integer bounds rounded outwards at scale $10^{12}$. The table takes the smaller bound at P and Q and rounds down. The separate floating screening scores are retained.

From the repository root these checks use only existing records.

```sh
d=model/candidate_laws/unison_thread/clock_past
python -m model.candidate_laws.unison_thread.clock_past.sharp | cmp - "$d/sharp.json"
python -m pytest -q "$d/test_sharp.py"
```

Byte equality of the floating screening scores assumes the original numerical platform. The integer certificates and sign comparisons can be checked independently.
