# How 32 recovers the source from a pair of reports

**2a and 2b · OW-03, OW-26 and OW-27.** Between matched arrivals observer 32 counts 756 local postings at zero supply and 756 at 3/16. **Every one of its signed contact totals agrees.** Yet the reports reaching 32 advance by (849,849) on the first and (897,834) on the second. Subtracting recovers the extra supply at each of three distant workers. From the same marks 32 can predict that 33 counts 780 postings in one comparison and 768 in the other.

[Signed books](records.json.gz) · [Native acquisition](acquire.py) · [Native reports](marks.py) · [Replay](read.py) · [Paths and forecasts](transfer.py) · [Long comparison](long.py) · [A fringe, a bearing and a release](PREDICTIONS.md) · [Two pulse trains predict the fall](OPTICS.md) · [A different supply](OLD_FLOW.md) · [One continuous change](JOIN.md) · [Three observers identify a mixture](MIXTURE.md)

## One preparation with four strengths

Use the [level-indexed repair law](../../../../../../../SPEC.md) on complete Level 0, opening 1744, stock four, placement 1. Take a fresh settled blank or clear one grant at 34 and then one at 37 (AB). At launch grant 3,000 each to 0, 2, 4 and 10. At 3, 5 and 11, after the intake containing that worker's nth receipt from 0, add

$$
\lfloor ns\rfloor-\lfloor(n-1)s\rfloor
$$

units there. The four strengths s are zero, 1/6, 3/16 and 2/5. On a separate prepaid control give each of those three workers 3,000 at launch instead. No later funding is needed on that control or at zero. The supply schedule at nonzero s is a laboratory intervention. This differs from both [the second flow](../../second_flow/README.md) and [the switched donor](../switched/README.md).

Keep both intake priorities and both traversal orders. Retain the signed books of all 38 workers through payment 960 from 0 to each supplied worker. Forty native runs give twenty pairs of identical records across traversals. A reduced payout calculation predicted the table before these native runs. The report prediction came after the signed records and before their report comparison.

## Match the signals

Number direct payments on each link separately from launch. Start with the 100th payment from 1 to 2. Upon receipt use the first subsequent issue along each of the following routes, then return in reverse by the same rule.

* From 1 through 2, 7, 8 and 25 to 32.
* From 1 through 2, 7 and 20 to 33.

Match issues and receipts by contact and occurrence. At each end include the opening event and exclude the next marker. Mark the issues at 1 and the arrivals at 32 and 33. Take a second launch H payments later on the same contact and then a third H later, using H in the table. The interior relay is a chain of recorded dependencies. It requires neither an added signal bit nor an assertion that a freely propagating ray traversed these contacts.

| Supply | H | G at 7 | K | P | Q | Advances of 0 and 11 at either receiver |
|---|---:|---:|---:|---:|---:|---|
| 0 | 357 | 246 | 0 | 63 | 65 | 849, 849 |
| 1/6 | 306 | 225 | 51 | 57 | 58 | 807, 756 |
| 3/16 | 336 | 249 | 63 | 63 | 64 | 897, 834 |
| 2/5 | 5 | 4 | 2 | 1 | 1 | 15, 13 |
| Prepaid | 5 | 4 | 2 | 1 | 1 | 15, 13 |

Observer 7 keeps the H arrivals from 2 and counts G receipts from 8 between the corresponding cuts. Launch n reaches the (n+1)th receipt at 7 from 2. The reader follows the original to locate it. Each observer at 32 or 33 instead uses just the **increments** a and b of the latest reports of 0 and 11 held immediately before the cuts. These are three ways to read the same comparison.

$$
K=(357G-246H)/99,\qquad
K=a-b,\qquad H=(357a-555K)/849.
$$

Here K counts additional units per supplied worker per period. For prepayment it measures the net draw from each reserve, even though no units are newly admitted. At each receiver form

$$
P=(3H+K)/17,\qquad Q=(65H+16K)/357.
$$

Observer 32 predicts **3Q receipts on each incoming contact and 2Q issues on each of three doors at 33**. Observer 33 predicts the corresponding 3P and 2P at 32. At 1 each signed type occurs H times. The replay checks these readings separately for both preparations and priorities. H is a count of identified payments. No clock is started by a scheduler step.

## Why 7 and the two receivers agree

Over a repeat the next door returns at each worker. Let $d_v$ be its payments through each door. Workers 0, 2, 4 and 10 pay all three doors on every visit, so $d_v=H$ there. Collection has coefficient zero. Away from these boundaries the balance is

$$
3d_v=\sum_{u\sim v} d_u+K[v\in\{3,5,11\}].
$$

The extra term follows from the schedule returning to its starting phase or the measured loss of reserve. All the remaining balances return. The homogeneous difference between solutions vanishes by averaging and connectivity to a boundary. The [reader](transfer.py) verifies both coefficient columns at every contact and checks every directed count. In particular

$$
357d_8=246H+99K,\qquad 357d_3=357d_5=357d_{11}=283H+185K .
$$

The first is the G calculation. Observer 0 receives $3d_3$. Observer 11 receives $3d_{11}-K$. Their difference is K. The same increments reach each marked receiver at the corresponding cuts. In particular, the difference between the marks held by 1 just before launch and those held by the receiver just before arrival repeats. The replay checks these increments on the matched records. No simultaneous source reading is assumed. Merely knowing that a payment occurred would leave the age of the report open.

We reconstruct the latest two marks carried along **all** payment paths by taking the maximum at each receipt and advancing each reporter on its own book. Subtract that reporter's last settled credit, clipping older values to zero. Before the selected cuts both entries are strictly positive. Each signed word between matched cuts at 1, 32 and 33 repeats entry for entry. So does the sequence of report increments, including the preceding report at the cut. Absolute report numbers advance. The independent service replay agrees with this reconstruction at every posting. The [native mark digests](marks.json) check both registers at every worker after every half-service. Values inside an intake are reconstructed in the registered posting order.

## What actually returns

Take the next issue from 1 to 2 after each return reaches 1. Moving a launch by H moves that issue by H. The reader verifies this for **every launch phase** of both routes. Several starts can share one later relay. These are causal comparisons made by following the signed originals.

On the blank at 2/5, launching at position 100 or one of the next four gives return gaps of 5 to 7 issues on this link through 32. Prepayment gives 6 to 8 despite identical totals and identical advances of the two source reports. The position-100 gap through 33 changes from 4 to 6. A fit to the complete turns cannot simply identify every relay gap with free light travel time.

**Longer control.** Increase the four reserves to 6,300, retain the same local supply rules and extend the blank through receipt 2,000 from 0. On strengths 0, 3/16 and 2/5 the first 960 receipts from 0 and the pages through that cut agree with the shorter acquisitions. Between 1 to 2 payments numbered 100 and 1,885 on zero and 2/5, or 100 and 1,780 on 3/16, there are respectively 5, 357 and 5 exact copies of the local comparison. The reader checks the signed words and corresponding report advances at 1 and 2 and at both distant receivers by following the original launches. This permits the [test of clocks using complete totals](PREDICTIONS.md) without assuming any price for a single issue.

## Reproduce

Run **python3 -IBS read.py**, **python3 -IBS transfer.py** and **python3 -IBS long.py**. With the model environment rerun **python3 -IB acquire.py**, **python3 -IB marks.py** and **python3 -IB long.py --native**. The [long checks](long.json) retain digests in place of a second set of full books. No physical timer or free probe was added in these runs.
