# Which echoes measure the source?

Four observers can match **188 complete exchanges** on each of two placements. The dates and tickets agree across placements. Even so, eight legs of those exchanges used a different chain of relays. Two extra bits on the requests let a receiver and its caller recover a source choice across three calibrated openings. On a fourth opening even the complete relay waits leave seven opposite-source pairs tied.

**2a · Detector. 2b · Shared records.** Level Indexed Repair v0.1, bounded Level 202, openings 1499–1502. The final law remains open. This tests the clock and routing assumptions behind [OW-27](../../../../../../../../../../../openwave/GRAVITY.md). It supplies no calibrated light ray, proper time or gravitational deflection. [Timing proof](TIMING.md) · [Plan and order of tests](PLAN.md) · [Exact readings](readings.json) · [Player cards](replay.json)

## The same receipt can conceal a different route

Start at the [four observers’ enrolled receipts](../README.md) on opening 1501. Use the same probe funding and sixteen successive clearances. At its next issue each caller puts request 1 on one payment. Each peer answers on its next issue after first hearing the request. The caller waits for the answer. Each end uses its original outgoing door for every subsequent issue of a fresh number in that exchange. All other payments copy the highest number received on that channel. A fresh stamp applies to one payment. Number the legs 1 for the request, 2 for the answer, 3 for the next request and so on. Incomplete exchanges do not enter the timing proof.

One passive byte per mounted channel carries six number bits and at most two reading bits. These are supplied instruments. The service never consults them. The twelve channels run together, with reverse traversal of independent registers and separately. All three give identical channel books. Muting all replies leaves the first outgoing question and no completed exchange. The original, unmarked paid words and all four observers’ clearance dates match throughout.

Change just the first of the [four grants](../../../../../../../../../../cut_variance/nested_sources/README.md) from 0 to 3, placement 10 to 11. All four observers have identical continuation books of actions and leg numbers. Follow the first copy of each number backwards from its destination. Each relay can identify the credit where it first heard that number and the issue that passed it on. The difference in its own receipt counts gives its wait. This method selects a particular chain of copies when several can carry the same news.

* At 564 the thirteenth request from 312 arrives at entry 4086, credit 2042 on both placements. It took **140 or 152 transfers**. The sum of intermediary waits was **55 or 60 credits**.
* At 724 the corresponding arrival is entry 4006, credit 1995. It took **142 or 154 transfers**, with **58 or 63** intervening credits.
* Eight of the 376 completed legs share exactly the same change from 78 to 81. A segment of 17 payments becomes 29. Counting the eight as independent source measurements would overstate the evidence. Summing credits from different homes counts receipts, with no inference of common duration.

## When two readers can identify the source

In each experiment, the apparatus learns only from paid contacts. The laboratory places one unit at either 0 or 3, with three independent switches for the other three grants. The correct answer is kept outside the detector. The following are complete counts on specified menus, with equal weight per placement.

1. **One bit.** Each new leg starts at zero. Each relay copies its first received bit and flips it once per further credit before forwarding. In the two discovery settings the request-13 bit is odd at 564 and even at 724 for source 0, with both reversed for 3. On the other fourteen placements 564 gets 8 right, 724 gets 10 right and both are right on 8.
2. **Two bits on one request.** Start 312 at its ninth new receipt after source clearance. This reproduces the original trigger on 1501. Start each request at (0,0). At each intermediary rotate (a,b) to (a XOR b,a), then toggle the second bit for each intervening credit. At 724 save the first arriving pair. The reply copies it unaltered to 312. Decode (1,1) on request 13 as source 0, all other pairs as 3. This separates all sixteen design placements on 1501. The frozen reading works at both ends on **8/16** on 1499 and **6/16** on 1500, including four failures where no answer returned by the cut.
3. **Two bits on five requests.** Use the same rotation, then XOR both bits of the local wait modulo four into the pair, high bit first. Save the pairs on requests **7, 8, 9, 11, 13**. A single table of 31 vectors separates 0 from 3 across the 48 placements on 1499–1501. Both ends receive the same vectors. On 1500 placements 0, 2, 8 and 10 the answer to request 13 needs one further round of the original three grants. The original failure and the paid extension are separate results. Every one of these 48 preparations informed the table.

**Test on opening 1502.** All sixteen answers return in the original window. The table gives two correct answers, two wrong answers and twelve unknowns. Even a fresh table cannot fix seven pairs of preparations. Settings 0 and 1, 2 and 3, and each neighbouring even–odd pair from 6 through 15 give identical ordered lists of intermediary waits for all thirteen questions. A reader restricted to those waits can score at most **9/16** on this menu, whatever its memory. Other contacts, later questions and readings besides waits remain possible.

## Two exact bounds on the calibration menu

The comparison class consists of deterministic relays with one common transition table. Each request starts in a fixed state. Each relay applies the table once, using the incoming state and its own intervening credit count. The detector sees the final states of a fixed subset of the first thirteen requests, in order. The leg number for delivery is separate. Neither endpoint dates nor labels of senders enter the classification.

| Opening | Placement with source 0 | Placement with source 3 | Only requests where the complete wait lists differ |
|---|---:|---:|---|
| 1499 | 2 | 11 | 7 |
| 1500 | 6 | 5 | 8 |
| 1499 | 0 | 1 | 9, 10 |
| 1500 | 6 | 7 | 11, 12 |
| 1499 | 4 | 13 | 13 |

These disjoint sets require at least five readings even if the detector gets every intermediate wait on a selected request. For the memory bound, the measured inputs are exactly 0, 1 and 2. Renaming the initial state to zero and padding with unreachable states embeds every smaller reader in the three-state class. [Exhausting all 3⁹ tables](detector.py) leaves an opposite-source tie for each, even with thirteen readings. The four-state construction above meets both bounds on the design menu.

## Why changing the funding order preserves the readings

Clear the same four grants one at a time in reverse order. A serial clearing can also be run with all grants present initially, reserving the later grants until their turn. Every chosen payment remains legal and the last clearing is complete. By the [law’s order independence for payment totals](../../../../../../../../../../../RULE.md), each station finishes with the same hand, stock, door counts and credit count. The order of its entries can differ. The probe starts with fresh detector memory. Both probe sites, 26 and 144, belong to the same lane. Starting on the other lane inserts only an empty visit before the first payment. Thereafter the deterministic service and local triggers give the same five readings for every such clearing order.

The serial control changed the pooled source books on all 48 design preparations and ten of sixteen on 1502. It preserved the subsequent numbered readings on all 64. This argument concerns actions and fresh reports. Other readers could consult the earlier books.

## Reproduce

Run from this directory. The [independent reader](read_trains.py) checks matching ordinals, local causality and every byte of the [design](trains.json.xz) and [additional](held.json.xz) continuations. Each compressed JSON file holds paid words or references the existing blank books. Each channel lists one byte per action in ascending home order and then journal order. The [native replay](capture.py) uses the [passive adapter](train.h), NumPy and a C compiler. It compares decompressed contents. The numbered controls add no payments.

~~~sh
python3 -IBS check.py
python3 -IB capture.py
python3 -IB capture.py --held
~~~
