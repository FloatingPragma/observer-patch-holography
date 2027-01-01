# One more neighbour beyond the four clocks

**2a and 2b · OPH-09 and OW-27.** Four observers have identical journals through clearance in two preparations. The work distances they measure afterwards have different ratios. A flight calibration based on those four earlier journals alone cannot use these distances at one speed per preparation.

[A longer local comparison](response/README.md) lets observer 7 predict all 256 work counts on four layouts. Several layouts still agree after a four-unit grant. Separated payments reveal the difference.

## A comparison on observer 8’s book

Keep the [bounded Level 202 echo tree](../README.md), seed 1477. Add just one working neighbour, 35, to 18 in place of one exit. Each keeps one resident. Only S, either 19 or 21, starts with extra units. Repeat with both intake priorities. The following comparison uses 300 extra units. We chose this smaller opening after exploring how far a payment could reach.

On both layouts P = 8 dates its issue to A = 3 and the close of the intake containing the reply by counting its receipts from S. Match each directed payment by ordinal and require the [same isolated intermediate replies](../PLAN.md). X is observer 0 and Y is 7.

| Path | P’s journal versions from issue to close | Receipts from S |
|---|---:|---:|
| P–A–P | 30 to 32 | 14 to 15 |
| P–A–X–A–P | 90 to 94 | 40 to 42 |
| P–A–X–Y–X–A–P | 210 to 216 | 92 to 95 |

For each fixed payer and priority the **entire expanded journals of P, A, X and Y** match across layouts. Observer 35 receives once from 18 and pays the collector. Observer 18 can tell the difference. The four observers could learn it by extending their comparison.

**A small distinguishing test.** On copies of either short settlement, fund Y once with four extra units. X and Y receive three further payments each on the original. With 35 present they receive four and five respectively. This holds at both priorities and for either payer. For a single grant of one, two or three at any one of P, A, X and Y, all four added payment words match across layouts. The [native comparison](distinguish.py) checks both traversals against the earlier books. Run `python3 -IB distinguish.py`.

## What the same four observers measure next

On separate copies of each clearance, fund P, A, X and Y in turn. Every hand returns and every earlier payment remains. One unit less fails restoration for every buyer. With 35 present, the turn counts on these four readers, in buyer order P, A, X, Y, are

~~~text
13113   5190   2457   1128
 5190  13840   6552   3008
 2457   6552  17199   7896
 1128   3008   7896  17296
~~~

For each adjacent pair subtract twice the shared count from the sum of the two self counts. Divide by the purchase to obtain squared work lengths for P–A, A–X, X–Y, respectively.

| Layout | Purchase | Numerators of $a^2,b^2,c^2$ |
|---|---:|---|
| [Original](../LIVE.md) | 5,894 | 3,279 · 3,541 · 3,669 |
| With 35 | 29,778 | 16,573 · 17,935 · 18,703 |

**Two routes already decide a transfer assumption.** Suppose the four earlier journals determine each round’s elapsed time less handling, up to a common unit per opening. Allow every visit its own handling and every S mark its own duration. If symmetric flight takes time proportional to the later surveyed lengths, the ratio of net flight on the X route to the direct route is $1+b/a$. The common conversion cancels. The same records would have to give the same ratio, yet $3541/3279 \ne 17935/16573$ for its squared increment $(b/a)^2$. Thus these clocks and handling rules cannot all transfer that way.

**Three routes test a different condition.** With equal additive P marks, repeatable shared legs and stable handling per station, the [three increments](../README.md#does-this-calibrate-a-flight) require $(h_P-h_X)/(h_A-h_Y)=(b-a)/(c-b)$, with P’s two endpoints combined. The required ratio lies strictly between 2.10489 and 2.10490 originally and between 1.82760 and 1.82761 with 35. Holding that ratio fixed fails even if the flight conversion changes. This leaves open handling informed by other records, a different ruler, and a failure of transfer from the survey to the free interval. No proper second, optical signal or gravitational delay follows.

## Coverage and controls

Counts are per payer and priority. The longer openings test the same three readings, with differing journals. The original long books match the [previous archive](../returns.json.gz). Mixed blocks fail the isolation test. An unmarked return lacks the required one S receipt per intake.

| Extra units | Layout | S | One mark | Two | Three | Mixed | Exits | Unmarked |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 300 | Either | Either | 11 | 4 | 1 | 4 | 24 | 0 |
| 24,000 | Original | Either | 847 | 362 | 105 | 248 | 1,960 | 0 |
| 24,000 | With 35 | 19 | 857 | 357 | 89 | 280 | 1,940 | 0 |
| 24,000 | With 35 | 21 | 857 | 356 | 89 | 280 | 1,940 | 1 |

All 10,594 timed returns follow the stated rule. Counting before intake close lowers the ordinary-priority readings by one and leaves reversed priority unchanged. These deterministic replays share records. Run `python3 -IBS read.py` to [verify](read.py) the [books](books.json.gz) and both bounds. Run `python3 -IB acquire.py` with NumPy and a C compiler to [repeat](acquire.py) all 16 openings and 128 purchases in both service traversals.
