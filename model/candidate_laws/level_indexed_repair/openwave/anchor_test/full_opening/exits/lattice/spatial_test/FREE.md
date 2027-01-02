# The same six returns at two different prices

**2a and 2b · OW-02, OW-03 and OW-30.** After all funding has cleared, give 8 **one unit**. It goes to 25 and returns. Then 8 hears 7 and 5. Then 25, 7 and 5 again. There is no grant in flight. The order in observer 11's earlier book predicts every payment, including the later ones at other detectors.

A calibration can make the two turns equal on 115 preparations. When we change the order of earlier grants, it misses 17 times. When a job saves two bids instead of one, the proposed doubling of frequency fails on **all 145** such preparations. Five of the records explain why changing the numbers in the calibration cannot suffice.

[Forecast before acquisition](FREE_PLAN.md) · [Frozen tables](free_times.json) · [Signed trials](free.json.gz) · [Reader and native replay](free.py) · [Proof about the five records](FIVE.md)

## What 8 and 25 can agree on

Issues 1, 4 and 7 from 8 all reach 25. Number issues and receipts from the release, separately at each observer. The three payments match these entries on all 260 selected starts.

| Payment | Issue at 8 | Receipt at 25 |
|---|---:|---:|
| First | 1 | 1 |
| Second | 4 | 2 |
| Third | 7 | 5 |

For example, after grants at 2, 10 and 33, the first interval from one issue to the next through the same door contains six working transfers. The next contains 56. The local issue count at 8 is three in both intervals. Other observers see a longer itinerary.

**Even arbitrary message waits cannot make both of these counters tick uniformly in one elapsed time.** Write $A_i$ for issue $i$ at 8 and $B_j$ for receipt $j$ at 25. Pairing payments and following local order gives

$$
 B_1 < A_2 < A_3 < A_4 < B_2 < B_3 < B_4 < A_5 .
$$

Let $a$ and $b$ be the shortest gaps on each respective counter in this comparison, and $D$ the larger of the two ratios of longest to shortest gap. The interval from $B_1$ to $B_2$ contains two gaps of 8. The interval from $A_4$ to $A_5$ contains two gaps of 25. Thus $Db>2a$ and $Da>2b$, so **$D>2$**. This assumes strictly increasing dates along the handoffs. It permits different units and origins. It leaves both observers free to use nonuniform readings. No claim of simultaneity or elapsed time per service step enters.

## How we prepared and priced the flight

Use complete Level 0 at opening 1744, stock four and placement one. On the [10,707 preparations](SHORT_METER.md), a one-unit calculation found 356 with at least seven issues at 8. Among these, 145 need zero bids for the job, 115 need one, 61 need two and 35 need more. We selected all 260 that improve on blank. The plan followed this inspection. No frequency of occurrence on other openings is inferred.

1. Clear the preparation grants individually. Run [11's test](SHORT_METER.md). From just its first 312 signed entries infer the next doors. Keep the start label for verification.
2. Test the [same job](PRICE.md) twice. On a probe at 26, listeners 13 and 16 need at least three receipts each. Try no bids, then the first cheapest winning list. Restore after **each** test by spending the remaining grants of a balanced 37-unit batch including that probe and bids. The [complete-turn proof](PRICE_TURN.md#why-the-same-job-is-still-available) applies. The checker verifies the balance and every shorter list. The two listener readings come from actual purchases.
3. Take seven continuations of this history. Clear one sequence of 24 grants individually in each. The first six are the six fixed blocks in 11's test. The seventh reverses the sixth. Each restores the doors and leaves different recent records. Release the single unit at 8, then let it reach collection. Only after that, send another probe from 26 as a follow-up.

In addition to blank we kept controls (2,12) and (13,34). Blank costs two bids and gives only five issues at 8. The two controls cost two and three bids yet give both turns. We ran two receipt priorities. Every forecast of a signed flight book and every predicted purchase agreed across 526 histories and 3,682 continuations. Repeating a preparation across settings tests invariance. These are deterministic comparisons.

## What belongs to the released unit?

The [one-unit theorem](../../../../../free_persistence/Single.lean) applies after clearance with one retained unit everywhere. From one issue to the next there is a single ticket in flight or a single receiver able to pay an extra unit. The paired receipts trace the same released capacity throughout. There are never two mobile units in this test.

The saving is measured **before** this flight. In the follow-up after collection, 16 receives zero on every bare probe across the 260 main starts. Checking all single bids shows that 64 starts now require exactly two and 196 more than two. No original saving remains available. This does not tell us that the lost saving travelled with the mobile unit. The detector measures what the entire preparation can buy.

## The clock test

Assign a positive duration from an issue $a\to b$ to the next issue $b\to c$. Use $a,b,c$ and the two payers that $b$ heard immediately **before** receiving from $a$. Their identities are on its book. Sum along the matched path. This is a proposed local handling and transfer model. The units are arbitrary.

We fitted the [joint table](free_times.json) by linear constraints making both periods equal across all 115 one-saving starts and six orders. Its costs range from 1 to 115 and the fitted period is 301. Missing entries cost one. We fixed the table before native acquisition and the seventh-order check.

| Comparison | Prediction for each period | Result |
|---|---:|---|
| One saved bid, six fitted orders | 301 | Both agree on 690 of 690 |
| Same starts, reversed grant list | 301 | Both agree on 98 of 115. The range is 279–373. |
| Two saved bids, six orders | 150.5 | Range 187–408. Neither nearest integer occurs. |
| Two saved bids, reversed list | 150.5 | Range 261–434. Neither nearest integer occurs. |

These numbers are **computed durations on the proposed clock**. They are not independent measurements in seconds. For (1,17,33) the new order changes the assigned periods to 301 and 373 even though every signed flight contact agrees. On (12,19) and (12,29), the first turn presents identical inputs to this clock in orders three through six. The prices differ. The half-period failure extends to positive real durations even with a [much longer memory](FIVE.md).

This tests the joint identification of a three-issue turn with a physical period, the earlier saving with rest energy, and the specified rule for adding durations. We cannot infer which identification to change from this failure alone. A rest standard for the mobile excitation and a measured matter wavelength remain open.

Run `python3 -IBS free.py` here. With the repository Python environment use `python -IB free.py --native` to replay the simulator. Each priority stores opening books and rows containing preparation, 11's measurement, bids, purchases and the seven continuations. Each continuation includes the final setup sequence, free flight and later probe as signed books. Prices exclude the separately funded instruments and restoration.
