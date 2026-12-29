# The source receives the 95-contact target’s clock report

On the standard bounded Level 202 opening, the original bit-2 source S reached target T at the earliest possible service, 95. T first saw the bit on its own **receipt 45** and reissued it on service 96. S later received a native report of **exactly T credit 45**, on **S receipt 245**. At the preceding S receipt the latest reported T credit was 43. The clock report took 99 further services to reach S, four more than the shortest working path. [Original bit and receiver](../../../joint/pair_line/return_scan/natural/information/README.md) · [Both endpoint books](books.json.gz)

| Source and target | Shortest contacts | T receipt with first source bit | S receipt first confirming that T date or later | T credit reported there | Services outward / back |
| --- | ---: | ---: | ---: | ---: | ---: |
| 158 and 225 | 5 | 7 | 13 | 9 | 5 / 5 |
| Passage 8, S and T | 95 | 45 | 245 | 45 | 95 / 99 |

The first source bit is present at release. On T receipts 44 and 45 the latest reported S credit was still zero. At T credit 46 the report advanced to S credit 6. A separate round trip therefore dates a **positive S reading**. S credit 1 first became known or exceeded at T credit 46, whose date first became known or exceeded at S credit 248. This brackets the exchange in **247 increments of S’s own receipt clock**. The corresponding native service ordinals were 2, 101 and 198. The short control gave S 1 → T 10 → S 16, with five services on each leg. All positive dates are threshold comparisons: one arriving report can confirm several earlier credits. [Independent reader](read.py) · [Earlier threshold protocol](../../../../interval_clock/README.md)

Of 792 positive receipt dates at the far source, T eventually confirmed the first 781. A corresponding target date returned to S for the first 751. On the near pair these counts were 1,741 and 1,738 out of 1,741. Through clearance the source-bit-erased controls produced exactly the same clock reports. The report contains an endpoint credit. Its arrival certifies that T reached the stated date. Its contents alone do not tell S which source bit T read on that date.

**2a and 2b · Ordinary transport and local clocks.** Both sources were initial marks, all working sites started with four grants, and the opening used placement 1 and seed 1477. Each working payment carried the largest endpoint credits its payer had learned. We selected the two existing passive clock channels by permuting compact home indices while preserving physical names, lane parity, hands, stock, collectors, masks and all door and priority orders. The four runs reproduced the original destination, order and compact word of every working issue and receipt through clearance, with only the selected bit erased in the two off controls. The counts test timing asymmetry on these paid paths. A physical round-trip speed, a return of the same energy-bearing object and a common duration per service require separate calibrations. [Acquisition](acquire.py) · [Registered comparison](PLAN.md)

The [observer-coordinate reconstruction](COORDINATES.md) dates 70 remote events using both far-end books and bounds a change in their relative receipt rate. The [one-way stamps](MOTION.md) strengthen that bound. A [stationary ranging test](RANGE.md) gives the exact upper distance allowed by a proposed clock tolerance.

Run `python3 -IBS read.py` to decode the local books, both reports and every return threshold. Run `python3 -IB acquire.py` with the law's dependencies for a full native replay.
