# Did the reply arrive before the next pulse report?

**2a and 2b · OW-26 and OW-27.** On complete Level 0, observer 11 sends a recognizable pulse to 18. Observer 18 can buy a reply that reaches 11 **before the next direct report**. With one unit less it reaches 11 **after** that report. With the start known, 18 can tell which happened by comparing two successive reports. A third observer, 0, distinguishes these controlled preparations on a separate contact. Its readings alone do not identify the order.

[Original records](pulse_return.json.gz) · [Native acquisition](acquire_pulse_return.py) · [Independent replay](pulse_return.py) · [Microscopic pulse and job prices](../../../openwave/anchor_test/full_opening/exits/rhythm/frequency/exchange/README.md)

## Compare three books

Use the same opening 1744, placement 1 and stock four as the microscopic test. Clear 37 alone or clear each of 33 and 37, or 34 and 37, separately in either order. Give 264 or 426 units to 1 at launch and 264 to 0 when its new receipt count reaches two. Count local issues and receipts separately from launch. Match payments at both ends by direction and ordinal.

On payment 51 from 11 to 18, observer 18 sees a jump of five in the reported credit of 11, to 155. This identifies the microscopic B pulse on these starts. The reply below means the next payment back through that door. Its ordering need not depend on the jump. At the end of this intake, the laboratory gives 18 zero, one or two units. A control gives it two instead at the intake containing payment 52. No grant advances the receipt clock. Use fresh copies for the four choices.

| Local comparison | Two now | Three controls |
|---|---:|---:|
| Receipts at 18 between the pulse and dispatch of its reply | 0 | 3 |
| Issues at 11 completed upon receiving the reply | 155 | 156 |
| Receipts at 11 since sending the pulse, including the reply, ordinary priority | 2 | 3 |
| Same, reversed priority | 1 | 2 |
| Increase in the credit of 11 reported to 18 on payment 52 | 2 | 1 |
| Payments from 0 to 11 between incoming payments 52 and 53 from 11 | 1 | 2 |
| Increase in the credit of 11 reported to 0 between those payments | 2 | 3 |

The same results hold six turns later. For turn $j=0,6$ add $5j$ to the outgoing ordinals from 11, $4j$ to the reply ordinal from 18, $15j$ to the absolute counts at 11 and $12j$ to those at 18. All the differences are unchanged. The 160 releases comprise five starts, two loads, two turns, four choices and two intake priorities. Reversing traversal reproduced all 160 prefixes.

## Why the two answers differ

The pulse is issue 153 at 11. It reaches 18 after 121 issues, on receipt 122. The next three doors of 18 lead to 31, 17 and 11. Only one unit is available above the retained balance. With two more, 18 pays all three before another receipt. Its first payment back to 11 after the pulse is payment 42, issue 124. On the controls **the very same ordinal** waits past three more receipts at 18. Its dispatch credit of 122 or 125 is read from 18's own book. Only 0 and 11 have their credits propagated as reports on this opening.

Write $P$ for the pulse, $R$ for this reply and $N$ for the next direct report from 11 to 18. Match the original issues and receipts and keep the order within each book. With two now the records force

$$
 P_{11,\rm send}<P_{18,\rm receive}<R_{18,\rm send}<R_{11,\rm receive}
 <N_{11,\rm send}<N_{18,\rm receive}.
$$

On all controls $N$ is sent and received before the reply is sent. This strict change of order survives arbitrary waiting times compatible with the books. On the fast return the entire round trip fits inside the interval between two consecutive payments from 11 to 18. With reversed receipt priority it even fits inside one receipt interval at 11.

Between sending $P$ and $N$, 11 receives once from 0 and, only on the fast return, once from 18. Its credit therefore advances by one or two. The acquisition samples 18's latest known credit of 11 at each of payments 51 and 52. Their difference gives this count. No extra acknowledgement field was added. Observer 0 can check the difference on its own signed book without reading either pulse detector. Its two incoming payments arrive three or six of its own issues apart.

## Can the total delivery lag be constant?

On all 160 releases, before the reply purchase, compare four direct payments from 11 to 18. Use the same turn shifts as above. Each receipt sits **after the first listed issue and before the next** in 18's signed book.

| Payment | Issue at 11 | Issues bracketing receipt at 18 |
|---|---:|---:|
| 45 | 135 | 106 and 107 |
| 46 | 138 | 109 and 110 |
| 47 | 141 | 110 and 111 |
| 51 | 153 | 121 and 122 |

Consider a proposed timing of these books in common units, with any relative clock origin. First suppose it respects strict local order, including a receipt strictly before the following issue. At 18 the receipt interval 45 to 46 strictly contains the issue interval 107 to 109. The receipt interval 46 to 47 lies strictly inside 109 to 111. **If the two indicated issue intervals at 18 last equally long, the first receipt interval is longer.** If 11's two send intervals also last equally long, the three total lags from issue to receipt cannot all agree.

The signed order alone does not preclude assigning equal times to adjacent postings. Allow either endpoint tie. Suppose now that issues at 18 have uniform period $T>0$ and the send interval 47 to 51 lasts four times the interval 46 to 47, as it would for uniform issues at 11. Write $a_n$ for receipt time and $L_n$ for total lag. Then $a_{47}-a_{46}\le 2T$ and $a_{51}-a_{47}\ge 10T$. The send intervals cancel in

$$
L_{51}-5L_{47}+4L_{46}
=(a_{51}-a_{47})-4(a_{47}-a_{46})\ge 2T .
$$

The largest and smallest of these three lags therefore differ by at least $2T/5$, even with ties. Neither the grants nor the pulse counts establish these timing hypotheses. Variable service or registration delays remain compatible with a fixed travel time.

## What this calibrates

This tests a local deadline and the cost of meeting it. It also gives an observable turnaround count at the responder and a bound in the sender's own clock intervals. The same contact and the same launch give different return counts when only the reply service changes. Zero intervening receipts does not imply instantaneous reflection. A distance from light still requires a physical timing standard, a bound on handling in that standard and identification of the signal as light. These runs do not measure a gravitational delay.

The direct return test was designed after examining unmodified microscopic books. The readings at 0 and the acknowledgement in the next report were identified in the new runs. These are deterministic checks on the stated preparation. Run `python3 -IBS pulse_return.py` here to replay the signed prefixes and the reports. With reference dependencies `python3 -IB acquire_pulse_return.py` repeats the purchases and checks the archive.
