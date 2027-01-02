# Can observer 23 time a repeated transmitter by counting receipts?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · seed 1486.** On the [earlier signed books](../SPANS.md) observer 40 repeatedly pays 23. Consider six copies differing only in 23's intake priority. Suppose 40 repeats its pattern of issue intervals up to one scale per copy. If the delay from issue to booking is constant within each copy, how regular could 23's individual receipt periods be?

The [check](transmitter.py) uses the [168 histories](../spans.json.gz) acquired before this analysis. The grant split and shift give 28 groups of six settings, including repeated records. This is a calculation on a different preparation from the [complete spheres](README.md). The final law remains open.

| First part of the six grants at 38 | Groups of six settings | Least possible maximum spread at 23 |
|---|---:|---:|
| 0 or 1 | 8 | $\sqrt{6}$ |
| 2 through 6 | 20 | $3$ |

Spread means longest divided by shortest interval between successive receipts at 23, within one copy. The maximum is over the six priorities. These exact bounds concern **only** the six receive lists and the corresponding issues by 40. Adding the rest of the timing constraints could raise them. A door or slot dependent delay that varies between visits is outside the hypothesis.

## Reading the counts

Within each group the seven other ordinary books match. After matching by payer, receiver and ordinal, the only changes at 23 are permutations inside runs of consecutive receipts. Each run contains exactly one payment from 40. One run in each book contains payments from all three senders.

Write $m_{ij}$ for the number of receipt gaps at 23 from payment $j$ by 40 to the next payment by 40 in copy $i$. Use a common scale for the issue intervals of 40 by converting units separately on each copy. In those units a constant transfer time gives the **same** duration $T_j$ for this span in every copy. The sequence of $T_j$ can be completely irregular.

Take priorities X = (10, 40, 38) and Y = (38, 40, 10). Over the matched spans the largest ratio $m_X/m_Y$ is 3. The largest inverse ratio is 2 in the first row and 3 in the second. If all periods in copy $i$ lie between $l_i$ and $K l_i$, then
$$
 m_{Xj}l_X \le T_j \le K m_{Yj}l_Y .
$$
Use the inverse inequality at its own maximizing span. Multiplication removes the two unknown units and gives $K^2\ge6$ or $K^2\ge9$.

## Attainment on the selected lists

In the second row set every $l_i=1$. In the first row set $l_Y=\sqrt{3}$ and the other five to $\sqrt{2}$. Choose $T_j=\max_i m_{ij}l_i$. The checker compares integer squares and verifies $T_j\le K m_{ij}l_i$ in every column. Divide each span equally into its recorded number of gaps. Extend any remaining ends by the local minimum. Place each issue by 40 a fixed positive time before the matched receipt. This realizes all selected lists.

Count the runs themselves instead. Each span now contains one step on every copy. Equal intervals are compatible with these reduced lists. The duration of each step is still free. To distinguish an irregular transmitter from an irregular wait, record arrival independently of the order in which the receiver enters payments. The [serial comparison](../SERIAL.md) gives a separate prediction for such a detector under supplied durations.
