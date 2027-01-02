# Two more observers count their next jobs

**2a and 2b · OW-03 · Level-indexed repair v0.1.** If the two [bills at U's appointments](../README.md) are six and five, H and Y will each pay **two jobs, then one, then two**. Reverse the bills and both will pay **one, then two, then one**. Each observer can check this in its own book. Neither participates in the purchase. The result uses the free originals of the same preparations and a retrospective choice of readings.

## A local question

H (65165) counts incoming payments from 64786. Y (65163) counts those from 65252. At the intake containing the $j$th such receipt count the jobs in the immediately following uninterrupted block of issues. Call this number $J_j$ at the observer doing the counting. No time comparison between H and Y is needed.

Use the two [full-turn prices](../turns.json.gz) on separate copies at P5 and P6. At **both** observers the following rule holds on every one of 96 openings on each of four panels.

$$
J_8-J_9=J_{10}-J_9=m_5-m_6.
$$

| Bills | Openings per panel | Jobs at H | Jobs at Y |
|---|---:|---|---|
| 6, 5 | 2 | 2, 1, 2 | 2, 1, 2 |
| 5, 6 | 3 | 1, 2, 1 | 1, 2, 1 |
| 6, 6 or 5, 5 | 91 | Constant | Constant |

The same differences hold for just one bit per intake. At H ask whether X paid in that intake, at Y whether V did. This is a check on the ordered prices. The total alone gives eleven for either changing answer. Each placement and priority repeats the same 96 designs.

## Were these jobs later?

In the unprobed [original books](../../../passive.json.gz) begin at the end of the P6 intake at U. Follow the next payment to C, matching the issue to the receipt by directed ordinal and checking the carried mark. After that receipt take the next issue on the specified link. Both paths end **before the first entry of the eighth marked intake** at their destination.

* U → C → X → H
* U → C → D → Y

The same order holds starting at each buyer's own prefix at the P6 stop. To H take X → H, C → X → H and V → H. D → C → X → H arrives in time on 87 openings. D → Y → V → H covers the nine misses but misses seven others. To Y take D → Y, C → D → Y, X → C → D → Y and V → Y. The [checker](check.py) verifies these paths, the clock receipts, companions and both ends of every counted job.

This places the reference prefixes before the readings. The sales are on copies. No bill was sent to either receiver, and the paths establish neither a travel time nor the transport of an identified excitation.

## Controls

**Change the launch at one opening.** On the [48 earlier launches](../../README.md), infer the full-turn prices from the recorded balances as in the [purchase test](../README.md#why-the-bills-are-comparable). The same differences hold. Here the absolute counts also follow. H pays $(7-m_6,7-m_5,7-m_6)$ and Y pays $(m_5-4,m_6-4,m_5-4)$. Both U paths arrive before the eighth marked intake. These price inferences use the older launch copies, separate from the native purchases on the 96 passive openings.

**What the receivers miss.** On opening 0 the bills are 6, 6. On 66 they are 5, 5. H and Y each have identical first 182 entries across this pair when the source marks are removed. This covers all three readings. The source marks can differ. A constant response alone cannot distinguish a constant phase from a half turn per intake at U.

**Wait longer.** On each passive panel continuing the alternating difference to jobs 10 and 11 fails on 69 openings at Y. At H this comparison still passes for all 96, then six fail for jobs 11 and 12. The records support a finite comparison.

Run `python3 -IBS check.py` here after the [purchase check](../check.py).
