# Seven gaps on a clock we kept closed

**2a and 2b · OW-03 and OW-30.** Observer 11 ticks whenever it hears from 0. Can the others predict **which ticks bring another payment and how many payments 11 makes between ticks**? With the stated funding they can. The prediction works for 780 earlier preparations and all 76 new ones. An extra unit late in the experiment changes the answer on both controls.

[Replay the seven gaps](https://ldc.floatingpragma.ai/?view=openwave&experiment=seven-gaps) · [Registered test](PILOT_PLAN.md) · [New signed books](pilot.json.gz) · [Reader](pilot.py) · [Proof of repetition](PILOT_PERIOD.md)

## A difference the two modes miss

On complete Level 0, opening 1744, placement one and stock four, settle first. Clear each preparation unit separately in the listed order. Start counting anew. Give 300 units at 1, then 300 at 0 when its new receipts reach two. Give two at 32 when its receipts reach 54. Finish each intake before acting.

Number the receipts from 0 at 11 from one. Start at pilot 127. Record the payments from 14 and 18 in the same intake as that pilot. Count the outgoing payments after that intake until the next pilot. Do this seven times, closing on pilot 134. Keep the same intake together under either ordering of receipts.

| Preparation | From 14 | From 18 | Outgoing counts at 11 |
|---|---|---|---|
| Blank | 1101010 | 1010101 | 3 2 2 2 2 2 2 |
| One at 2 then one at 10 | 1101010 | 0101101 | 2 3 1 3 2 2 2 |

Both give fifteen outgoing payments. Even the [five earlier signals](MODES.md) agree in full at blocks 15 and 18. The missing difference comes through 18. More generally, read the two component sequences at block 15. Of 780 preparations, 62 give a pair of the familiar component sequences. Applying the earlier shift equations to those components predicts all three other sequences at block 18 on only **12 of 62**. This transfer changes the preparation and reverses the earlier inference.

## A prediction from the other books

The panel consists of 0 through 31 except 11. It sees local postings, including receipts from 11, and can match each original payment by sender, contact and ordinal. It receives neither 11's notebook nor a preparation label.

1. Group an ordinary observer's intake with its outgoing payments in response. All ordinary panel members start with one retained unit. They receive at most three at once, receive no fresh grant and spend the full intake at their next opportunity. Their runs of receipt signs and issue signs therefore identify the groups. At 0 and 1 start at their funding marks and use successive trios of issues. The reader checks their remaining balances, including enough to reach the last pilot. At 0 any earlier payment to 11 still counts towards its ordinal.
2. Give the trio sending pilot 106 index zero. In the [service order](../../../../../../service.c) a payment to an ordinary panel member puts the response group one position later. Consecutive groups of the same member are at least two apart. Consecutive full trios on a continuously supplied pilot are exactly two apart. These relations track order and admit silent opportunities. No duration per position enters.
3. Each inequality $x_j\ge x_i+d$ propagates a lower bound forward from zero and an upper bound backward. Equality gives two inequalities. Keep a date only if the bounds meet. For each sender, 14 and 18, require a dated payment to 11 before index zero and another at or beyond 14, and exact dates for **every** intervening payment. Indices 0, 2, …, 12 decide the two seven-entry patterns alongside pilots 106 through 112.
4. [Seven pilots repeat](PILOT_PERIOD.md) on these preparations, so move the patterns forward by 21 pilots. Every gap must have one payment from 0 plus the two indicated bits. Observer 11 spends that sum before the next pilot. The proof checks the repetition separately. The predictor has no access to the state used to certify it.

## Which entries came early enough?

The registered windows ended at 17 times each observer's [issue count per turn](../../rhythm/clocks/read.py). For some peripheral observers we could not trace the end of that window to 11's last issue before pilot 127. We therefore also ran a **stricter check after seeing the answers**. Start at 0 sending pilot 126. Trace predecessors through panel members alone using local order and matched payments. Trim each registered window to that past and recompute all bounds. The trim uses the senders' and receivers' own contact lists up to the traced events. It needs no entry at 11. Every retained input precedes the target by a witnessed path. No additional forecast message was sent.

| Panel | All registered windows proved early | Both streams and seven outgoing counts correct | Correct after trimming | Distinct outcomes |
|---|---:|---:|---:|---:|
| Blank, singles and sorted pairs, ordinary priority | 477/780 | 780/780 | 780/780 | 102 |
| New triples, each priority | 65/76 | 76/76 | 76/76 | 29 |

There were no incomplete forecasts. The new triples append each possible station to (2,10) and separately to (34,37). The original panel informed the rule. The [registration](PILOT_PLAN.md) preceded the new tests. These are finite comparisons with repeated outcomes.

## Break the forecast

Give 18 one extra unit after the intake that reaches 212 new receipts. It ends at 214 on the blank and 213 on (2,10). The registered input windows remain identical to their controls. Both forecasts now miss both streams under both priorities. The outgoing counts become **3 2 2 3 1 3 2** and **3 2 2 2 2 3 2**. An unreported late grant defeats the repetition argument.

This establishes a comparison of observers' records on a funded clock. It leaves the physical duration of a tick, the energy of an undriven oscillation and a wavelength measured by independent rulers open.

Run `python3 -IBS pilot.py` and `python3 -IBS pilot_period.py` here. With the model dependencies `python3 -IB pilot.py --native` also repeats all 160 new acquisitions, including reference and late-grant copies. The larger original panel uses the separate [signed replay](../../rhythm/frequency/local/transfer/prompt.py).
