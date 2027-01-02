# How quickly can 96 return a payment?

**2a and 2b · A range test on [ADVANCE](ADVANCE.md).** In the first group A purchase, observer 33 records four consecutive entries, beginning at entry 123 of the purchase.

| Entry | Payment |
|---:|---|
|123|33 pays 96|
|124|33 pays 38|
|125|38 pays 33|
|126|96 pays 33|

The corresponding entries at 96 are 86 and 87. Observer 96 has exhausted its extra funds. It needs this receipt to pay 33 and does so on the very next local entry. At 38 the corresponding entries are 127 and 129, also in that order. So the round trip through 38 fits strictly inside the one through 96.

The work survey puts **38 farther from 33 than 96**. If these lengths give round-trip flight times with one conversion factor, the four entries impose a lower bound on how much of the echo time 96 spends handling the payment. In group C this fraction must exceed **5.0859%** on the indicated echoes. The inputs to this test are the signed intervals and the competing range prediction. It uses neither weighted cuts nor a new inversion of the purchase equations.

[Signed suffixes](advance.gz) · [Replay](nested.py) · [Preparation and offers](advance.py)

## Reading the intervals

Use the first sixteen purchases on the settled Level 2 seed 1492 bank, four in each of A through D. At each neighbour start from its local advance. Add one for each receipt and subtract one for each issue. Tag a direct echo if the neighbour has zero remaining surplus just before a receipt from 33 and the next local entry pays 33. Match both legs by directed ordinal. The receipt is necessary for this reply. The [separate Level 202 timing experiment](../../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/README.md) follows an individual job and times paid notices. Here two different neighbours answer the same observer. More generally a passage through a neighbour just requires a call, receipt, later issue back and delivery, in that order. It need not be financed solely by the call.

Name a pair $i,j$ whenever an echo through $i$ contains a passage through $j$. Require dates in common units strictly respecting the signed order at each worker. Write $R_i$ for the sum of stationary outward and inward flight times between 33 and $i$. Let $w$ be the duration at $i$ from receipt to reply in this particular echo. Then
$$
 R_i+w>R_j,\qquad \frac{w}{R_i+w}>1-\frac{R_i}{R_j}.
$$
The two nested endpoints are strictly inside. All intervening handling at $j$ can be left free. No assumption about spacing of receipts or issues enters the bound.

Test the hypothesis $R_i=K\sqrt{G_{ii}}$ with a common $K>0$ and the independently measured work Gram matrix of that group. In the ordinary priority all sixteen purchases contain the pair $96,38$. The table counts these occurrences across the four purchases in each group. The last column is the infimum $1-\sqrt{G_{96,96}/G_{38,38}}$, rounded down to ten decimal places.

| Group | Direct echoes through 96 | Contain a passage through 38 | Handling fraction |
|---|---:|---:|---:|
| A | 184 | 81 | 0.0178539497 |
| B | 194 | 81 | 0.0401901287 |
| C | 206 | 105 | 0.0508594975 |
| D | 171 | 71 | 0.0192002767 |

Under reversed priority the same work matrices and the same four echo counts give **no positive lower bound**. The only pairs are $0,96$, four in A, four in B and six in D. In these groups $R_0>R_{96}$ under the tested hypothesis. C has no pair. Equal round-trip times on all three links also have zero infimum in both priorities.

## Sharpness on all seventeen local books

Even require one common positive turnaround $w$ for all tagged echoes on the three links within a purchase. The exact constraint is
$$
 w>\max\left(\{0\}\cup\{R_j-R_i : i,j\text{ appear as a nested pair}\}\right).
$$
On ordinary A through D the maximum is always $R_{38}-R_{96}$. This is checked against every additional pair, including the passages through 0.

Here is why no other entry raises this threshold. The replay verifies three facts directly.

1. On each edge the two directions interleave in the same order at both endpoints, matching by directed ordinal.
2. All tagged echo intervals on 33's book are disjoint.
3. Strictly inside each, all issues precede all receipts.

Fix arbitrary positive one-way flights with the given sums on the three links. Date the two endpoints of an echo through $i$ exactly $R_i+w$ apart. Place its interior issues in order very near the start and its interior receipts in order very near the end. The strict inequalities leave room to make every enclosed passage through $j$ longer than $R_j$. Treat each uncovered entry as a singleton. Separate the blocks and singletons by gaps larger than all three $R_j$.

These choices assign dates at the three neighbours on their contacts with 33. Translate each outgoing issue at 33 forward by its flight time and each incoming receipt backward by its flight time. Each translated list is strictly ordered. The only delicate case is an issue followed by a receipt on the same link, which is exactly the lower bound just enforced. Fill all other entries in each neighbour's book in order between or outside its assigned dates.

Proceed outwards on the tree. For a remaining edge, take positive stationary flights small enough that translating its already dated contact list preserves its strict order. This is possible on the finite list by fact 1. Fill the new worker's book and continue. Collector exits impose no further order on these seventeen books. This construction assigns no metric to the outer branches. It proves sharpness for the three tested spokes, with free local spacings and unconstrained exterior flight times.

## A more restrictive clock can fail

A fixed duration per labelled entry at 33 would make the duration of an echo the sum of the charges after its opening issue through its final receipt. In every one of the 32 books there are two tagged echoes through 96 with identical intervening words except for one extra issue to 38. Strictly positive charges would make the durations different. So stationary flights and a fixed direct turnaround cannot both fit that clock.

Even ignoring issues, the first purchase in A gives the two receipt words $(38,96)$ and $(0,38,96)$ in the ordinary priority. Positive credit prices by sender alone also fail there. Free handling can still accommodate a difference.

A calibrated upper bound on the handling fraction at 96 would be a new comparison. For example, at most 5% on just one of the indicated C echoes would exclude the work lengths as common-speed ranges. No such upper bound is supplied here. These tests leave the physical surface, its relation to entropy and the gravitational response open. Both candidate area functionals of ADVANCE use the same work Gram matrix, so even confirmation of all three spoke lengths would leave their choice open.

Run `python3 -IBS nested.py` in this folder.
