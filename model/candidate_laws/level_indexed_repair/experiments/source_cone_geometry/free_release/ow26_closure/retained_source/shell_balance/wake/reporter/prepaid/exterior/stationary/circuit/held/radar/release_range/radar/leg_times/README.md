# Which part of the echo took longer?

On both parked B3 shots, 27 sent a registered pulse to 23 through 20 and heard the reply through 20. Both shots preserved the original source prices. On the short shot **20 forwarded the pulse on its next journal entry**. On the long shot it first received **two more payments from 27**. The dates at 27 locate more than two complete receipt intervals inside this second wait. [Preparation, ticket identities and source controls](../README.md)

Give each successive receipt interval at 27 duration $P$, the same on both copies. Assign strictly increasing dates to causal successors and express gaps in 27's units. Only 27's intervals supply a duration standard. Remote observers need no shared clock origin. The table gives every restriction on the eight issue and receipt dates of the registered echo. Endpoints in each open interval follow the indicated order.

| Endpoints in travel order | Short shot, cut 0 | Long shot, cut 2 |
|---|---|---|
| 27 sends → 20 receives | Both between 27 credits 2 and 3 | Both between 2 and 3 |
| 20 forwards → 23 receives → 23 replies → 20 receives → 20 forwards home | All five between 2 and 3 | All five between 5 and 6 |
| 27 receives the reply | At 3 | At 6 |

On the long shot, 20's first receipt precedes the separate ticket from 20 that reaches 27 at credit 3. Before forwarding to 23, 20 receives the third ticket from 27, sent after 27's credit 5. Thus the **outward wait at 20 alone** exceeds $2P$ in this dating. On the short shot the whole echo is shorter than $P$. Even after removing *all* waiting at the reflector 23, the long shot exceeds $2P$ and the short shot is under $P$. The positive difference outside that reflector exceeds $P$.

### Sharp joint bounds and a common flight

In units of $P$, let $a$ be the first flight, $u$ the outward wait at 20 and $e$ the sum of the five remaining gaps (three flights and waits at 23 and 20). Every gap is strictly positive.

* The short echo requires $a+u+e<1$.
* The long echo requires $e<1$, $e+u>3$ and $a+u+e<4$.

These bounds characterize the **joint** feasible set. Subtract the successive gaps backwards from the dated return to obtain exactly the intervals in the table. The reader checks every causal comparison between the selected endpoints and all 27 receipts against the full journals. Any dates satisfying these strict comparisons extend to the other endpoints of the finite causal order. Insert each undated event after its dated predecessors and before its dated successors. This also shows why any one transit can be arbitrarily short. Independently, each of the four transit durations is strictly below $P$ on both shots.

Any four common positive transit durations whose sum is below $P$ fit both journals. Choose the waits at 23 and on 20's return small enough for the short shot. Keep those six gaps fixed and let 20's outward wait vary over the ranges above. A concrete pair uses $P/10$ for all seven short gaps. Change only 20's outward wait to $3P$ for the long shot. The reader fills in dates for all 42 and 88 issue and receipt endpoints. Conversely, holding the outward wait fixed in 27's dating fails however the flight times and other waits are chosen. The observed echo difference therefore allows identical flight times on all four legs.

### A check using 20's own receipts

On the short shot all three receipts at 20 fall between credits 2 and 3 at 27. On the long shot, 20's first receipt is before 27's credit 3, its third is after credit 5, and its fourth is before credit 6. All comparisons here follow actual tickets. The first two complete intervals at 20 therefore span less than $P$ in the first exposure and more than $2P$ in the second. Their mean more than doubles on 27's calibration. In the long shot alone the next complete interval at 20 spans **less** than $P$. Any conversion assigning both stations constant receipt periods in a common dating fails within that shot, whatever the two rates and offsets. Proper waiting time at 20 would require an independent local duration calibration.

Replay with `python3 -ISB read.py` in this directory. Both archive collars produced the same books in the parent acquisition. This check uses the stored tickets and the Python standard library. [Verifier](read.py) · [Observer books](../books.json.gz)
