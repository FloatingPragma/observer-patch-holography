# A second exchange inside 46’s wait

**2a and 2b · Bounded Level 202, q97, seed 1477.** While preparing its [reply to 27](../../README.md), 46 pays 31 and hears back. Could 31’s own clock predict how long that takes at 46? The two earlier exchanges below **rule out counting receipts** with repeatable travel and a fixed relative rate. With independently measured phases the same comparison could determine one more wait at 46.

## Which payments belong together?

Use the [two purchases](../PLAN.md) on A after 18[57], with one unit moved from 46 to 14. Count each direction separately since the opening. Start with 46’s issue to 31. At 31 take the first payment back after its receipt. No other payment from 46 intervenes there in the selected comparisons. This identifies a possible route for the information. The books do not identify an isolated probe or imply that the arrival triggered the reply.

| Further transfer | 46’s issues 33, 34 get replies | 46’s issue 37 reaches 31 | 31 sends back | At 46 |
|---|---|---|---|---|
| 31 → 50 | 34, 35 | 31[204] | 37 after 204 | 46[189], issue 37, 46[190] |
| 50 → 31 | 34, 35 | 31[203] | 38 after 205 | 46[189], issue 37, 46[190] |

Using reply 37 in the second purchase would count a payment already received at 46[187]. The three entries at 46 in the last column are consecutive.

## A test with no shared time zero

Let $T$ be the span at 46 from issue to return and $W$ the span at 31 from arrival to dispatch. If the two flights sum to the same $F$ in 46’s units each time and 31’s intervals convert at a constant positive rate $r$, then $T=F+rW$. Test each purchase separately.

* **31 → 50.** Issues 33 and 34 give receipt counts $(W,T)=(1,2),(1,3)$. The two waits at 31 have identical signed contacts. At 46 the second trip inserts a receipt from 27.
* **50 → 31.** The counts are $(1,1),(2,1)$. The trips at 46 have identical signed contacts. At 31 the second wait inserts a receipt from 50 and a payment to 50.

Either pair contradicts the equation. The same argument excludes any clock adding a fixed positive increment per signed contact, even if prices depend on observer, peer, direction and purchase. The records alone leave timekeeping and repeatable travel confounded.

## What an independent phase could recover

For two different measured waits use $r=(T_{34}-T_{33})/(W_{34}-W_{33})$ and $F=T_{33}-rW_{33}$. Require both positive. If uncertainty permits equal waits, the difference need not identify a rate. Predict $T_{37}$ from $W_{37}$ alone after that calibration. Subtract it from the span 46[189] to 46[190] to recover the wait from 46[189] to issue 37.

**Constructed durations only.** The [fixed-flight construction](../../../../../../../openRSI/switch/FIXED_LEGS.md) assigns eight units of flight to 12–27 and one to each other matched payment. Consecutive local entries are at least one unit apart. It supplies example phases for the algebra. These are artificial units, with no measured oscillator or gravitational interpretation.

| Transfer | Example $(W,T)$ for 33 and 34 | $W_{37}$ | Predicted and checked $T_{37}$ | Span at 46 | Recovered wait |
|---|---|---:|---:|---:|---:|
| 31 → 50 | (18,20), (56,58) | 1 | 3 | 4 | 1 |
| 50 → 31 | (11,13), (22,24) | 9 | 11 | 12 | 1 |

Both give $r=1,F=2$ by construction. Even these additional phases leave the full wait at 46 from receiving 27’s payment 37 to sending reply 37 **either shorter or longer** across purchases. Postpone by 40 the first purchase’s incoming payment from 27 and all its successors, and the second purchase’s outgoing reply to 27 and all its successors. The waits are 29 and 53. Undo the first shift on the incoming payment alone, keeping its flight fixed. They become 69 and 53. Only the issue at 27 and receipt at 46 move. Every comparison in the table, every date at 5 and every receipt date at 27 stays fixed. A local phase reading from 46[188] to 46[189] on the first purchase would distinguish the assignments.

Run `python3 -IBS read.py` here. The [replay](read.py) settles the two [original books](../../returns.json.gz), matches the [additional registrations](../phase.json.gz) and checks each assignment against 19,786 entries, all signed orders and flights, and 1,268 delivered marks counted from the opening.
