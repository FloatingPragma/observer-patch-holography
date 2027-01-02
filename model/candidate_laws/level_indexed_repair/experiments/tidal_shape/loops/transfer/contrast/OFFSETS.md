# An earlier return at 79 predicts what 110 will hear

**2a and 2b · bounded Level 202 q97 · Level-indexed repair v0.1.** At its own receipt 31, observer 79 can predict the mark it will send on the payment received at 110's receipt 22. On **66 of 66** two-buyer grants on a third opening, the rule fixed on the first two gave the exact answer. A different comparison on these same books gives an interval at 79 whose duration ratio survives an arbitrary stable offset for each payer. This second result assumes the specified timing equations. Independent proper time and the final law remain open.

## A test that transfers

Use the [two-buyer protocol](../../../../../openRSI/switch/transit/intake/pulse/README.md) at ordinary priority, seed 1477. Twelve buyers receive seven units each, one unit moves from 46 to 14, then each of two distinct buyers receives one more. A and B have 132 purchases between them. Omit the six already seen among the [fifty earlier purchases](RETURNS.md). Keep all 66 choices on [opening C](../../../../../openRSI/switch/transit/intake/pulse/NEXT.md), whose preparation differs from either of the first two.

Write $M_k$ for the latest credit of 54 delivered to 79 by 79's own lifetime receipt $k$. The [original plan](OFFSET_PLAN.md) predicted mark 36 at 110 if $M_{31}-M_{29}=4$, otherwise 35. Four misses on A and B led to a new rule. Before reading C, [freeze three samples](THIRD.md) and predict

$$
\text{mark at }110[22]=
\begin{cases}
35 & (M_{27}-M_{23}, M_{31}-M_{27})=(8,7),\\
36 & \text{otherwise}.
\end{cases}
$$

| Grants | Best constant | Original forecast | Three samples |
|---|---:|---:|---:|
| A and B, 126 | 95 | 122 | 126, selected here |
| C, 66 | 55 | 65 | 66, fixed in advance |

The first rule missed A 29–50, B 0–29, B 0–50 and B 29–50. The 54 mark advanced by three, but 79 needed a later intake before replying. The same thing happened on C 29–50. All five replies carried 36. Among the first twelve post-cut marks of 54 at 79 through credit 31, **no two fixed positions** separate all A and B answers. The [check](offsets.py) finds a conflicting pair of grants for every choice of two positions. This minimum applies to that single reporting stream and fixed positions. The three-sample forecast was selected after examining A and B. C is a transfer check on a new preparation of this apparatus, with no error estimate for a wider population.

**What was actually recorded?** Register 54 and 79 on one native replay, then 79 and 110 on another. Verify the same signed words everywhere against the earlier archive and reverse service traversal. The first registration supplies the inputs. The second supplies the answer. The matched payment order puts 79[31] strictly before 110[22] in every case. The indices are on different observers' clocks. The two registrations are separate experiments. No simultaneous access to both is assumed.

## A different question on the same records

Suppose a reader dates a close later or earlier by a stable amount specific to its last payer. An [interval between different payers](HANDLING.md) can change even when all records and all underlying prices agree. Select endpoints of width one with the same last payer. The two shifts cancel. The original measurements below use the registered pair of credits at 79. The duration calculation also needs the other readers' matched payment books.

Set $m=M_{31}-M_{29}$. On all 192 purchases $m$ is three or four. In every case a directed path of first-service payments from 79[29] to 79[31] has exactly $2m$ arrows. The reader constructs the path lengths and checks agreement at every join. This is a count of matched steps under the service rule. Its conversion to duration requires another argument.

Use [directed prices with separate signed handling changes](HANDLING.md) within each purchase. Allow the last-payer shifts above. Let $R$ be the base round price of 0 through 5. On each book eliminate the loop differences from the path sums and require the indicated endpoints to be single closes with the same final payer. The following predictions used the original plan throughout. A failure includes a missing endpoint, an unmatched payer, or a ratio that the equations fail to force.

| Forecast | A and B, out of 126 | C, out of 66 |
|---|---:|---:|
| $[29,31]_{79}=mR$ | 126 | 66 |
| $[31,33]_{79}=5R$ | 122 | 65 |
| $[6,10]_{145}=9R$ | 110 | 58 |
| $[21,24]_{108}=4R$ | 109 | 58 |

Thus the reported advance of 54 and the earlier interval at 79 agree in these units throughout the test. The additional comparisons show the limit of transfer. The books do not establish that a physical clock assigns these prices, and a recording delay that depends on previous traffic need not cancel. The [detour through 35](CLOCKS.md#how-a-detour-defeats-another-clock-proposal) breaks the relation to the mark with one more unit. No propagation speed, matter field or curvature is inferred.

## Reproduce

Run **python -IBS offsets.py** here. It also checks the first fifty purchases used to choose the intervals. With native dependencies run **python -IB direct.py** and **python -IB direct.py --third**. The [acquisition](direct.py) compares both orders and each source word before retaining the two traces in the [A and B](offsets.json.gz) and [C](third.json.gz) archives. The independent reading checks the marks by following payment predecessors.
