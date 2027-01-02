# A fixed pulse and two fixed listeners

**2a · OW-02 with the OW-04 free release.** One complete Level 0 opening passed all controls out of 2,048 tested. For the job below, 13 and 16 each certify the same minimum extra bids **2, 1, 1, 0**. The two listeners are observing one flight. Charging separately for their two results would double count the work.

[Plan fixed before the runs](https://github.com/FloatingPragma/observer-patch-holography/blob/a7f4e93141d18ccedf8873846ca9b571abec84d1/model/candidate_laws/level_indexed_repair/openwave/anchor_test/full_opening/exits/TWO_PLAN.md) · [Signed records](two.json.gz) · [Independent replay](two.py) · [Native acquisition](acquire_two.py) · [Why these observers](OTHERS.md)

[One flight covering all 108 directions](lattice/README.md) · [Two priced echoes](range/README.md) · [Return periods](free_clock/README.md) · [Timing limits for all 38](free_clock/BOUNDS.md) · [A blind operator and a second measurement](switch/BLIND.md)

## What the listeners agreed on

Give every worker four units, placement 1, ordinary priority. Allow ordinary settlement. At opening **1744**, sites 34 and 37 each have one unit and their next payment goes to collection. A single grant at either pays out immediately, leaves that site's balance unchanged and advances its next response by one door. There is no extra traffic anywhere during that preparation. Its record is a terminal debit. The two sites have separate working neighbours, 23 and 29 at 34, 30 and 26 at 37.

On fresh copies do neither, one or both preparations. Clear any additional bids. Then release **one** probe at 26. During the free flight, require the third arrival at **each** of 13 and 16. Each listener counts receipts after the common test release on its own book. No local ticket is read as an elapsed time.

| Preparation | 13, receipts | 16, receipts | Least extra bid to reach three at both |
| --- | ---: | ---: | ---: |
| None | 0 | 0 | 2 |
| 34 | 2 | 0 | 1 |
| 37 | 0 | 0 | 1 |
| 34 and 37, either order | 3 | 3 | 0 |
| Twice at 34 | 2 | 0 | — |
| Twice at 37 | 0 | 0 | — |

The successful flight makes 120 payments including the terminal one. At local credits 94, 95, 96, **13 hears 2, 22, 14** and **16 hears 27, 5, 19**. Both had 93 receipts before the test. Equal credit numbers carry no simultaneity claim. They have disjoint payer sets. No intervention occurs in flight.

**Why the minimum is exact.** Buy either missing grant and the probe books on the single become those of the pair. Buy both from the blank. The two orders give the same signed probe books at all 38 workers. With a single grant anywhere, the most 13 receives across the entire bid and probe is **two**. The most 16 receives is **one**. These are maxima over all 38 bidders, taken separately for each listener. The [clearance theorem and price proof](README.md#why-these-are-the-minimum-prices) exclude any cheaper timing for that same probe. Thus even an intervention that used every arrival during bidding could not buy either third receipt for one unit from the blank.

Set the one-grant saving at 34 to 511 keV. The measured pair saving is two grants or **1,022 keV** on this scale. In particular, the isolated 37 preparation saves one grant even though neither listener hears anything on its zero-bid test. The price comes from the additional work needed for a fixed job.

## Where the prediction failed

The listeners, probe 26, eligibility rule, threshold, duplicate controls, order reversal, cheaper-bid test and seed range were fixed before the new survey. The forecast asked whether **at least one** pair would pass. It did not name 1744. Of 2,048 settings, 1,952 gave no eligible pair. The remaining 96 gave 114 pairs. The following checks are applied in order.

| First reason for exclusion or result | Pairs |
| --- | ---: |
| The double failed to reach both thresholds | 94 |
| The blank already reached both | 1 |
| A single bid could reach both after clearing | 4 |
| Joint prices correct, but an individual threshold was already reached on the blank or a single | 10 |
| Both still individually informative, duplicate preparation buys both | 0 |
| Individual checks and duplicates pass, but counting all receipts fails to exclude a cheaper timing at one or both listeners | 4 |
| Every check passes | **1** |

Fifteen pairs give the ordinary joint prices if bids clear before the test. Of these, six have a duplicate preparation fooling exactly one listener and two have a duplicate reaching both. Those counts test the duplicates independently of the order of exclusion in the table. Neither duplicate reaches either threshold in the strongest case.

**What this supports.** The same price difference is measurable at two fixed receivers with no vacant traps or edited working doors. Settlement selects which sites have the required next response. The laboratory selects an eligible pair and supplies the test, the collection rule is part of the law, and the unit is an anchor. This comparison alone does not establish an electron identity, a universal rest-energy meter across arbitrary jobs or an inertial mass. The very low prevalence limits how far the result transfers. No claim of an OpenWave award is made.

Run `python3 -IBS two.py` offline. With the native dependencies run `python3 -IB acquire_two.py` to renew the whole census.
