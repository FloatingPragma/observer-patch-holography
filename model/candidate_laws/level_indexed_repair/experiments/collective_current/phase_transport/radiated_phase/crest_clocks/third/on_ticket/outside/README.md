# Can another observer overturn the clock comparison?

[Two clocks with different senders](PAIR.md) bound a relative period on one blank train. The same calculation shows where the three-clock comparison fails.

**Two more books rule out the original pair of uniform clocks in window 55.** They establish an order reversal missed by the 17 observers. A different pair of clocks works even with every working book in each of four complete windows. The order fixes useful intervals. It still allows different elapsed times within them.

This is level-indexed repair v0.1. The final law remains open. The [plan](PLAN.md) separates the discovery on the radius 52 preparation from the held tests on three other radii. [Settled continuations](books.json.gz) · [Reader](read.py) · [Order calculation](order.py) · [Native acquisition](acquire.py)

## 2b · A contradiction from five payments

On the [short train](../README.md), F (62737) counts receipts from P (63112). R (62742) counts receipts from F. In window 55 compare ticks with equal ordinals.

* F tick 264 is entry 1581. F pays R at 1582. This payment reaches R at entry 1592, R tick 264.
* R tick 265 is entry 1600. It precedes F tick 265 by the chain below.
* F tick 268 is entry 1605. F pays R at 1606. This payment reaches R at entry 1618, R tick 268.

| Issue | Receipt | Ordinal on that directed contact |
| --- | --- | ---: |
| R at 1601 | 62739 at 1611 | 267 |
| 62739 at 1612 | 63116 at 1609 | 269 |
| 63116 at 1610 | 63119 at 1596 | 269 |
| 63119 at 1597 | P at 1585 | 266 |
| P at 1586 | F at 1589 | 265 |

The difference between two affine clock dates is affine in the ordinal. It cannot be positive at 264 and 268 and negative at 265. This excludes every offset and positive period ratio. Removing either new book, 63116 or 63119, restores an affine fit on this panel. The other eight choices of one payer at F and one at R [already fail](../README.md) with 17 books. The gaps and blanks give the same exclusion of the selected pair. In window 59 the reversal is near the end. There the selected pair still admits a ratio strictly between 272/273 and 1 on the short full train.

No extra grant causes the reversal. Enlarging the observer set exposes a path through previously unreported payments. The original comparisons remain valid on their original books.

## 2a · A local correction and a failed prediction

Keep R counting F. B (62832) also counts F. On the observed preparations F pays R and B alternately, beginning with R, when other contacts are omitted. Use dates $n+1/4$ at R and $n+3/4$ at B for receipt $n$. These fractions specify an order convention. They have no independent physical calibration.

On the radius 52 records F's nth pilot receipt follows exactly $n-1$ issues to B. If F has already paid R for the nth time, put that pilot receipt at $n+1/2$. Otherwise put it at $n$. This one-bit prescription fails in **18 of the 54 held continuations**. At radius 60 a pilot receipt can follow only $n-2$ issues to B. In the 19 books a causal path then puts that receipt before B's preceding mark, in conflict with the predicted date.

A simpler count works throughout this panel. At each pilot receipt F counts its prior payments to R and B, obtaining $r$ and $b$. Use

$$t_F=1+(r+b)/2.$$

This is the midpoint between successive marks in the chosen R and B convention, including a virtual opening mark at $3/4$. In these trials there is at most one pilot receipt per gap. For further receipts in a gap the [reader](order.py) bisects the remaining interval, using only earlier local entries. The amount of subdivision is supplied.

### Why it extends beyond the panel

Replace each named R or B tick by its issue at F. Leave F's own pilot receipts in place. Any strict precedence among these events respects the resulting local order at F. Indeed, the [service](../../../../../../../../SPEC.md) delivers each issue in the same half-service. An issue and a receipt at F occur in different half-services. Two payments from F to different neighbours in one half-service can give no path from one receiver's receipt to the other in that half-service. Both receive before either can issue again. Each door is used at most once in a visit. This argument uses service to prove a restriction on order. No service index enters a date.

Thus any strictly increasing dates in that local order respect all causal paths, including paths through other working stations. On a finite acyclic order they extend to all unmarked events by leaving sufficiently small positive steps between the pinned dates. This guarantees compatibility, even for an uneven pilot. It does not show that the quarter-period placement is forced. R and B share a payer and are not independent physical standards.

## 2b · How much agreement is forced?

The [check](read.py) transfers the last known tick of each clock along every matched lane in each 19-book panel. The [native replay](acquire.py) also does this for every working book in four windows. There are no assumptions about an issue's latency beyond strict precedence. Each row gives the interval of possible B periods in R units if both are uniform. The offset is eliminated by [comparing all lower and upper bounds](../chronology.py). The intervals are open.

| Traffic radius, window, gap | Working books | Entries | B period | F pilot receipts bracketed directly |
| --- | ---: | ---: | --- | ---: |
| 52, 55, 2 | 9,212 | 3,373,482 | 265/266 to 272/271 | 226 of 273 |
| 52, 59, 2 | 10,588 | 3,827,446 | 281/282 to 282/281 | 225 of 283 |
| 60, 63, 6 | 12,056 | 4,585,915 | 295/296 to 297/296 | 241 of 298 |
| 60, 67, 6 | 13,626 | 5,029,051 | 301/302 to 303/302 | 249 of 304 |

Together with the 19-book panels, one common offset and rate allow exactly $301/302<t_B/t_R<303/302$. A direct bracket means the preceding R or B mark in the proposed order causally precedes the F receipt and the receipt causally precedes the following mark. This holds for 941 of 1,158 receipts. Even there the two inequalities do not force the midpoint.

### A flight comparison that survives

On both original short full trains, B's seventh receipt from F is entry 42. B pays F at 43 and F hears that payment at 44, before the launch at F entry 47. The [five priced first deliveries](../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt/README.md) end at **B entry 54, its ninth receipt from F**. They still fit strictly inside two B periods. The upper bound of 0.48965 periods per work unit therefore holds in B units with a uniform B clock. Comparing with the long guide still needs the two laboratories' period conversion. No assignment to F's pilot or to the unpriced returns is needed for this implication.

## Replay and limits

Run `python -IBS read.py` here. With the native dependencies run `python -IB acquire.py`. The archive SHA-256 is `f4002712eab7eb8207c4e2b335279cc9e7c4e99b82c5b5f12d308b9dac0d082e`. The archive holds the 19 unmarked books per trial and the whole-window clock precedences on the four indicated trials. The latter are recomputed from all working books at acquisition. The check matches the original twelve unmarked histories through settlement and the 54 previously recorded prompt prefixes after removing the labels.

The windows have different outer banks and service orders. Matching a prefix does not equate the continuations. The checks are exact on these bounded Level 202 preparations. Repeated launches and common prefixes supply no independent sampling error. Transfer of a local order or a relative period leaves the link to proper time and rest energy open.
