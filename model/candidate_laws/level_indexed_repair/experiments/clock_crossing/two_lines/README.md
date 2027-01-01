# Which signal arrived late?

**Level-Indexed Repair v0.1, complete Level 3.** Station 1455 learns
three source labels from a single payment by 1452. Change the
starting door at 2119. Now 1455 receives one of those labels on
that payment and the other two on the next payment by 1452.
Both readers still record the same sequence of payment operations
and the same reports of each other's clocks through the test.

This gives a way to distinguish a change of delivery from a change
of clock units. No relabelling of a clock can split a single
receipt into two. It leaves the duration between receipts open.
The final law remains open.

## 2a · A measurement with one distant switch

Use [the registered opening](../../../SPEC.md) with seed 78191,
placement 1 and four units per working station before the changes
below. Register numbers here refer to that opening. Read 1455
(home 727, lane 1) and 2302 (home 1151, lane 0). An intake at
1455 is a run of credits closed by a debit. Its date is the median
of the three cumulative counts by payer at the end of that run.
Two contacts must keep delivering once per intake for that date
to count intakes. Check this in the books. At 2302 take a close
every three credits. Neither convention assigns seconds.

Five stations each start with a different label. A payment copies
all labels its payer has learned. For each label, read the first
payment at 1455 carrying its bit. Then find the first close at 2302
whose report of 1455 reaches or exceeds that payment's credit.
This confirms knowledge of a prefix. It need not copy that exact
credit or single out a particular route.

| Third door at 2119 | Sources seen by 1455 | Payer | Credit at 1455 | Intake | Close at 2302 |
| --- | --- | --- | ---: | ---: | ---: |
| 2114 | 2208, 2438, 1344 | 1452 | 15 | 5 | 8 |
| 2112 | 1344 | 1452 | 15 | 5 | 8 |
| 2112 | 2208, 2438 | 1452 | 17 | 6 | 9 |
| Either | 1302 | 1450 | 14 | 5 | 8 |
| Either | 1472 | 1448 | 13 | 5 | 8 |

Reversing the receiver priority changes the relevant credits
15 and 17 to 13 and 16. The split, intake dates and returns
survive. Restore the missing unit at 2116 and all five arrive
in intake five at either setting. The counterfactual comparison
requires two openings. Within one opening 1455 can tell directly
whether the three bits arrived together.

Compare each pair with the same priority and one missing unit.
At 1455 the first 1,176 operations (direction and door or payer,
without payload) and 589 peer reports agree, each counted
separately. At 2302 the common lengths are 3,615 and 597.
The next entry of each sequence differs. The endpoint records
including the payload already differ during the measurement.
The claim concerns exactly the two stated clock inputs in this
window. A predictor with access to the distant setting has more
information.

## 1 · How the switch works

[The opening](switch.py) uses the branch from 2116 to 2119,
then one of the following routes to the same receiver.

    2119 → 2112 → 1345 → 1440 → 1447 → 1442 → 1465 → 1470 → 1467 → 1450 → 1455
    2119 → 2114 → 1349 → 1350 → 1347 → 1444 → 1469 → 1470 → 1467 → 1450 → 1455

Both routes are installed in both runs. Along the supply path,
including its continuation beyond 2116, lane 0 starts with four
units and lane 1 with one, excluding the receiver. Set the third
door of each to point towards 1455. Withhold one unit at 2116.
At 2119 only the initial hand changes. All five sources lie off
the two branches and are nine contacts from 1455.

A full dispatch pays all three doors. With two units to spend,
the payer misses its third door. A station that would have had
exactly three units to spend now has two if just that payment
fails. It misses its own third door in turn. Its next full turn
again pays all three. This argument requires the other payments
and the stated reserves. A receiver with a surplus can absorb
the loss. Check the actual issues along the path in
[the reader](labels.py), including the return to full service.
The clocks use no service index.

**First arrival rule.** Count positions from the receiver at
position zero. For an omission starting at odd position g,
the missing issue at position i is on half-service g−i+1, counting
the first lane-0 dispatch as one. A source at odd distance D
cannot reach the receiver in fewer than D dispatches. To reach
it in D, every hop must reduce the remaining distance j by one
and leave at opportunity D−j+1. Hence on such a path a missing
edge matters only if

    g − i = D − j.

When these are the only missing issues on the leading routes,
the first possible payers are exactly the last neighbours on
shortest paths avoiding those coincidences. Necessity follows
from the distance bound. Sufficiency follows by forwarding
the persistent bit on each available edge at the next opportunity.
[The path calculation](routes.py) works backwards from the
receiver, keeping all shortest paths. It uses the opening roster
and the chosen intervention, with no tag readings.

This calculation predicts who can deliver at the first opportunity.
For a blocked signal, arrival on the **next** intake and the return
three closes later are separate forecasts tested in the records.
The agreement of the readers does not turn a dispatch into an
observer's elapsed time.

## 2b · Comparisons and failures that led to this test

The other receiver is 2265, paired with 1338 on the bounded
Level 202 patch. This is a separate preparation with an absorbing
boundary. All numbers below count specified readings. Many reuse
the same books, routes and sources.

1. [Two lines](COUNT.md) give 228 correct return spans in 228
   eligible comparisons at stock four. At stock two just 4 of
   75 agree. Both measurements use the same causal order.
2. [Miss one outside payment](pulse.py) at one of ten positions,
   plus an intact control at each receiver. All first 120 entries
   of each of the 13 interior books agree across interventions.
   For centre closes 5 and 10 the unperturbed tip credit brackets
   are (6,25) and (21,40). With the loss at position 19 the second
   becomes (21,39). Grouping every three credits gives spans (5,4)
   instead of (5,5). Counting only the first-priority neighbour
   keeps both at five. At each receiver the latter rule gives
   506/506 span pairs and 418/418 eligible returns. Grouping by
   threes gives 302/506 and 232/412. A second intact payer agrees
   with the first on the spans. That last check followed the test.
3. [Change each inlet](detour.py) in turn. Use a separate length-27
   path per inlet, with the intact case and a loss at each odd
   position through 27. For every centre close j from 5 through
   10, time the first reported credit at least 3j. Of 540 readings,
   534 arrive at intake j+4 and return at close j+7. Six on the
   patch arrive and return one later when payer 2116 misses the
   relevant payment. All six skip to 3j+3. This is why the next
   test uses a persistent label.
4. [Five labels](label_runs.py) at distance seven, both priorities,
   same 90 openings. Treating a spare final inlet as protection
   predicts 896/900 dates and returns. On the patch 2106 with
   the loss via 2414 and 2124 with the loss via 2418 both arrive
   late under both priorities. The loss also cuts the other
   shortest path farther back. Reversing priority changes 274 of
   450 first credit numbers and none of the intake dates.
5. [Fresh sources](route_runs.py) at distances 3, 5, 9 and 11,
   with gaps at D and D−2. Deleting a missed edge for the entire
   route at gap D gives 239/240 correct predictions. When 1440
   sends to 1455 at gap five via 1450, an edge it needs is already
   available again. Its signal reaches intake three, one earlier
   than forecast. Accounting for the opportunity corrects this
   case retrospectively.
6. **New check after that correction.** On Level 3 via 1450 use
   distances 3, 5, 7, 9 and 11 with no loss and with a loss at
   D+2. Select all predicted delays and fill to five sources by
   address. All 50 first payer sets, dates and return closes
   agree, including 11 delays. All five pairs of operation
   prefixes at 1455 agree through the expected intake. The
   single-hand switch above then keeps even the local omission
   fixed while changing which labels travel together.

These are signals with supplied labels. The test establishes
neither persistence of a localized material excitation nor an
independent period, speed or mass. A propagation model based just
on a clock rate must also account for the split at a single payer.

## Reproduce

From this directory, the first four commands read the archives
with Python 3.10 or later. The remaining commands settle new
openings with the native kernel, NumPy and a C11 compiler. They
compare the decompressed bytes without replacing the archives.

```sh
python3 -IBS read.py
python3 -IBS pulse.py
python3 -IBS detour.py
python3 -IBS labels.py
python3 -IB acquire.py
python3 -IB feeder.py
python3 -IB feeder.py --detour
python3 -IB label_runs.py
python3 -IB route_runs.py
python3 -IB switch.py
```

[Acquisition](acquire.py) and [the supply paths](feeder.py)
record settlement fingerprints. Each primary line or feeder run
and each switch opening checks opposite traversals. The label
tests check payment prefixes against their unlabelled operations
in the feeder runs, allowing the reversed receiver priority.
The readers pin SHA-256 of the decompressed archives. Run
[the tests](../../../test_two_lines.py) for the numerical
certificates and a changed-payload control.
