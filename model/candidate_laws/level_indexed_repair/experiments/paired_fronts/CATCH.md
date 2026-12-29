# How much of the flight can D and X read?

The long release from 1940 and a six-payment substitute give the
same catch at X. Even the follow-up at eleven stations leaves them
tied in the [origin experiment](../particle_identification/photon/charged_target/converted_pair/ORIGIN.md).
A report from 32676988 reaches X with its first receipt after the
long launch. A grant at 32676965 gives the same compact receipt
with a reported credit of zero. X can now distinguish the two
preparations without asking for the route after the flight.

This is level-indexed repair v0.1 on the bounded optical guide.
The final law is open. The count below concerns completed transfers
under a single grant. The conversion to proper time or rest energy
remains open.

## 2a · One reading at the catcher

Use the [registered test](CATCH_PLAN.md) with no signal bits.
D = 32676894 pays X = 32676889. Keep the two physical homes of
each reporting pair intact. Assign the even register to slot zero
and the odd register to the other slot. Each clock registration
uses its own copy. Read just the latest credit delivered at the
receiver's first receipt. The decoder receives neither the source nor the circulation.

| Launch | Transfers to X | Credit from 32676988 at X |
| --- | ---: | ---: |
| 1940 | 5,167 or 5,169 | 1 |
| 32676991 | 8 | 1 |
| 32676988 | 7 | 0 |
| 32676965 | 6 | 0 |

A grant does not advance the credit of its recipient. The reporter
only signals that a receipt occurred there. The eight-payment control
therefore rules out identifying the long launch from a positive
report alone. On all four preparations X records the same compact receipt
from D. The extra work at X is one task in each case.

## 1 · What the original payments imply

In each archived flight, the portion before B = 32676891 has no
repeated station. From B the flight goes to 32676884, back to B,
then to D and X. Each visited payer starts with one unit. X starts
empty and the opening needs no work. The single grant activates
exactly one station. Each payment then leaves exactly one further
station able to pay until it reaches X. This proves by induction
that a launch later on the simple prefix, including the first B,
takes precisely the corresponding suffix. No skipped station has
used a door needed by that suffix. The repeated B still makes its
two payments in the original order.

Every receipt of the registered station advances its credit.
Its next payment carries that reading. Since there is only one
surplus, every later payer learns at least that reading. No later
credit can be learned unless that station receives again. At the
first receipt at D or X, the report of any upstream station is
therefore its number of receipts along the preceding segment.
This is the mechanism behind the [decoder](catch_clock.py).
The route table is calibrated from the two original flights.
The argument does not extend to an arbitrary guide or overlapping
flights.

## 2b · Read the count with neither launch nor circulation supplied

The two paths have the same last 5,165 stations starting at 2037.
Let h count the transfers remaining to X, from 4 through 5,164.
At B use its first visit and subtract one credit for the return.
The adjusted report is one if the length exceeds h and zero
otherwise. X can read the even stations.
D can read the odd ones and confirms the
same final D to X payment. The decoder uses only one of these
readings on each identically prepared copy.

1. Ask at h = 4,099. A zero leaves lengths 4 through 4,099.
   Twelve further binary comparisons suffice.
2. Otherwise ask at 2037. A zero leaves 4,100 through 5,164.
   Eleven further comparisons suffice.
3. Otherwise add to 5,165 the number of positive reports at
   2035, 2038, 2042, 2047 and 2044. These cover every possible
   earlier recipient.
   Station 1940 can issue but never receives on this menu.

There are 5,166 possible lengths. Twelve binary questions have
only 4,096 answer strings, so thirteen is optimal in the worst
case for this question family. It is a bound on repeated copies.
The two slots do not interrogate all these stations in one run.

X alone with even reporters cannot generally recover the count.
Replacing the launch at 1940 by a launch at 2035 deletes just one
receipt, at the odd station 2035. Every even report at X remains
the same. Even with both readers the launch is sometimes ambiguous.
Launching at 2038 on one circulation or 2042 on the other gives
the same subsequent station list starting at 2037. Every report
agrees and both lengths are 5,165.

## What was rerun

The [reader](catch_clock.py) checks all 10,330 launch and direction
choices by the suffix argument. Of these, 8,356 use thirteen reports,
1,966 use twelve and eight use seven. Only the transfer count was
asked for. The locations, opening, two route tables and ability to
repeat a preparation are supplied.

The [native runs](catch_clock_acquire.py) separately test nine
launches per direction with a collar of width three. They include
both sides of the first split, the junction, both long launches,
the six-payment substitute and B. All 18 answers agree with the
original paths. They take 194 registered copies. The four witness
controls run in both directions at widths three and four, adding
16 copies. Reversing service order on each of the 210 copies
preserves the receipt and settlement fingerprint. There is only
one active payer at a time, so reversal is a consistency check.

The [record](catch_clock.json.gz) lists each trial's circulation,
launch and ordered answers. Each answer gives the registered
station, reader, delivered credit, compact word and fingerprint.
The [plan](CATCH_PLAN.md) specifies which entries the prediction
may use. From this directory run `python3 -IBS catch_clock.py`.
With NumPy and a C11 compiler, `python3 -IB catch_clock_acquire.py`
repeats the settlements and checks the uncompressed record byte
for byte. Its SHA-256 is
`5d3e2d199eca485ddd9d336b6671e58b799ab1f9208a1ce39c58919e2dc95618`.

These reports establish preparation history. B can receive twice
along one flight. Counting those visits does not determine the
[electric response at B](../particle_identification/photon/charged_target/converted_pair/CATCH.md)
or the number of products at X.
