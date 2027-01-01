# Five more receipts let one observer predict seven other answers

**2a and 2b · Level-indexed repair v0.1.** After a direct Z reading, one member of each prepared pair can tell J whether the signs they received agreed. J then predicts **2,688 of 2,688** products on matched releases at the other seven settings. With the same funding and the same final contact counts at every station, suppressing the comparisons costs **1,344** correct predictions.

This changes which descriptions agree on all accessible comparisons. The [earlier exterior calibration](../after/request/README.md) keeps the private operators' books closed. Here the three V operators can act on those books. A [ten-outcome description](TEN.md) suffices for all twelve enrolled preparations, and a smaller matrix model gives a test of which measurements observers can actually perform.

[Plan](PLAN.md) · [Five reports](books.json.gz) · [Shorter predictions](SHORT.md) · [Shorter records](short.json.gz) · [Replay](check.py)

## Who knows what?

Start at the end of the [original Z release](../README.md). J has three incoming signs with product $z$. In each pair V has received its own sign followed by U's. Each V compares **only its first two receipts**. Write $d_i=1$ for opposite signs and 0 for equal. [OpenRSI's comparison](../../../../../../../../../../../../../openRSI/measurement/clock/SEPARATE.md) pools two such reports. This experiment brings all three to J through actual payments.

| Placement | J | V on arm A | V on arm B | V on arm C |
|---|---:|---:|---:|---:|
| Complete Level 4 | 1028 | 1563 | 21 | 77 |
| Bounded Level 202, widths 5 and 6 | 32674306 | 32674421 | 33360901 | 32676905 |

The apparatus permits A and B to send before a marker from C if their signs differ and afterwards if they agree. A goes first when both choose the same side of the marker. Then C sends before or after a marker from A by the same rule. Only the operator at the relevant V reads the two signs. The slots and forwarding instructions are supplied laboratory operations. The labels A, B and C at J mean the incoming doors of the three physical routes.

For each launch, V pays through its outlet. Every next sender must actually receive from the preceding contact. It turns through the necessary doors to pay the next contact on the original path, including any payments through intervening doors. The apparatus grants the required issues at V and one fewer at a forwarding station because a payment has just arrived. Other service is held until the last report. J receives no grant or instruction. Ordinary service then runs to settlement.

Exactly 67 units are granted for the five reports. The amount at each station is constant across preparations and the control. The native run credits each grant when needed. They could all be credited before the reporting slots while the holds remain in place. An earlier grant only increases available stock until its original position, changes no door or mask and writes no receipt. The mounted list and final balances are unchanged. Funding therefore need carry no sign information. **The order of paid messages does carry it.**

Every report payload at J is 7. At receipts 4–6 J sees how A and B compare with C. At 7–8 J sees how C compares with A. For example, ACB followed by CA means A and C split while B agreed. The split number is $v=d_A+2d_B+4d_C=5$. Switching from U to V on a split arm reverses that factor of the product. For a question $s$ selecting V on its set bits, predict

$$
r_s=z(-1)^{d_A s_A+d_B s_B+d_C s_C}.
$$

We compared with the [other original releases](../books.json.gz) of each of 64 instructions in each gate order at each placement. Each forecast uses only J's Z and five incoming directions. The matched copies supply the comparison answers. There was no simultaneous measurement of the other settings.

## What the control distinguishes

Force the three comparison reports late. Keep both markers. All eight answers inferred by the same reader now equal Z. Exactly half of the seven other predictions fail at every placement. After settlement the local numbers of issues and receipts agree station by station across all preparations and both policies.

Give equal prior weight to the balanced Z and M pools in the [OpenRSI test](../../../../../../../../../../../../../openRSI/measurement/clock/SEPARATE.md). Guess M if exactly one of A and B split. On each placement and order J succeeds **80/128** times. Even the complete writer instruction cannot do better. The best decision from J's entire settled control word gives **64/128**. This distinction depends on who may act on a retained record. It survives every relabelling of elapsed time.

## How many payments?

OpenRSI suggested [two shorter permission lists](SHORT.md). Run one representative per output split pattern at each placement in both traversal orders. Reusing an arm takes the same path, paying through two intervening doors before each repeated forward payment. The replay checks those contacts as well as the delivered order.

| Split number | Four reports, 40 grants | Three reports, 21 grants |
|---:|:---:|:---:|
| 0 | ABCA | ABC |
| 1 | BCAA | BAC |
| 2 | ACAB | ABC |
| 3 | CABA | ABC |
| 4 | ABAC | ABC |
| 5 | BACA | BCA |
| 6 | AACB | ACB |
| 7 | ACBA | CAB |

All eight patterns separate in the four-report version. The three-report version separates exactly the five enrolled patterns 1, 2, 5, 6 and 7 from one another. It would misidentify 0, 3 or 4 as 2 if that enrollment were assumed. With fixed counts per arm and only arrival directions, three payments give at most six permutations and two give at most two. These lengths are minimal for the respective tasks. The last direction is predictable from the counts, so J can decide by receipt 6 or 5 respectively, even before the final payment.

Run `python3 -IBS check.py` here. With the [native dependencies](../../../../two_returns/README.md#replay), run `python3 -IBu acquire.py` and `python3 -IBu short.py`. The [full acquisition](acquire.py) and [transfer](short.py) both retain the original Z words as prefixes. The reports use an ordered laboratory protocol and fresh copies on the specified placements. No comparison establishes an autonomous emission rate, a physical duration per credit, or a probability law for preparing the tickets.
