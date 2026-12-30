# Two independent paid marks inside the fork's turn

Y now hears **two identifiable payments** after it receives the near science signal and before it forwards that signal. The vacant landing O can also date its own pilot issue and its later science detection on one journal. Between those events O issues **two further payments on the ring and zero on the bypass**. Both runs use a vacant C, the same complete path of science tickets and the same O→Y pilot door. This is a clock reading that changes when the guide changes. [Preparation](PLAN.md) · [Signed journals and source bids](books.json.gz)

## What changed in the experiment

The [four-motor control](../README.md) sends a timing payment from F (…788054) to Y (…788051) on every complete turn. The fifth motor at O (…788060) sends a second payment to Y. All five motors pay all three of their doors 19 times. The apparatus collects each timing payment on delivery, including pilots received by a fellow motor or the source. It releases the ordinary science voucher at 15 when P has heard its third original pilot. The science voucher travels freely to Y and then to its actual landing. Y's program has no trigger, waiting rule or extra booking.

| C preparation and guide | Science landing | Inside Y's receive→forward interval | Further issues by that landing between sending its enclosed pilot and detecting science |
|---|---|---|---:|
| Vacant, ring | O | F mark 9, O mark 9 | 2 |
| Vacant, bypass | O | F mark 9, O mark 9 | 0 |
| Occupied, ring | F | F mark 8, O mark 8 | 1 |
| Occupied, bypass | O | F mark 8, O mark 8 | 1 |

On both collar widths 14 and 18, every science payment uses the same payer and payee as the four-motor control. Every science issue and receipt word agrees on the two ring preparations and the vacant bypass. On the occupied bypass the final payment carries mask 15 in place of 7. The extra pilot at O can carry the source mark onto this last payment. The [reader](read.py) checks that difference explicitly. The B and C source bids, including the offers and both ends of the successful payment, reproduce the old opening and closing books on every arm. The original motor holdings are restored. The work-distance and angular comparisons remain those measured on the [held ruler](../../central_direction/README.md).

## What the landing can time

On each vacant preparation the ninth O→Y pilot carries the same payload, mask 5. Y has already received science when that pilot arrives, and Y next pays O with science. Those recorded contacts give a **causal round-trip bracket** from O's pilot issue to O's science detection through Y. The science signal had a separate origin at 15. Its receipt at Y precedes the pilot receipt, and its release and routing require no response to the pilot.

Provisionally graduate each motor's consecutive issues by thirds of one turn. Distinct events on one book have strictly increasing dates. O measures a ring bracket strictly between **2/3 and 1 turn**. Its bypass bracket takes **less than 1/3 turn**. Either statement uses O's own clock within that preparation. No comparison of numerical clock origins between stations enters either bracket.

Let *v* be the time from Y receiving science to the landing detecting science. Write *a* for the transit from O's pilot issue to Y receiving that pilot. The part of the round-trip bracket after Y's pilot receipt lies inside *v*. Thus on the vacant ring, *v > 2/3 − a_ring*. On the vacant bypass, *a_bypass < 1/3*. A held upper bound of **3/10 turn** on *a_ring − a_bypass* would imply *v > 1/30 turn*. The guide changes the earlier circulation, the books, and O's service ordering. Matching the pilot door, ordinal, payload, source bid and probe trajectory establishes no numerical bound on that change in pilot transit. It requires independent calibration.

## How much resolution does the angular comparison need?

Use a common duration unit, with each motor's issues separated by 1/3 and each single-payer stream of 19 receipts separated by 1 in its local journal. Allow a separate phase for every one of those clocks in every preparation except P's pilot stream and **each** of Y's two pilot streams; carry the phases of these three receiver streams across preparations. Their origins relative to each other are free. These graduations and correspondences are supplied timing hypotheses. The test assigns dates only to observer events in the registered causal order.

Let *s* be the vacant ring's total duration from P's issue to O's detection and *t* that total on the occupied ring. Let *v₀* and *v₁* be their outgoing intervals from Y's receipt to detection. The finite differences of the paid clock inequalities imply

- *v₁ ≤ 5/3*, *t ≤ s + 2/3* and *v₁ ≤ t*.
- If the two local Y receipts are separated by at least *h* turns within each of the 19 pairs, the first two bounds tighten to *v₁ ≤ 5/3 − h* and *t ≤ s + 2/3 − h*. The vacant Y interval encloses both marks, so *v₀ ≥ h*.

The exact reader checks these implications at the stated test values by propagating rational bounds through all issues, receipts and journal orders. To bound the angular timing ratio, write *x ≤ v₀*, *D* for the upper bound on *t − s* and *K* for the upper bound on *v₁*. For *x ≤ s ≤ K − D*, the ratio *v₁ t/(v₀ s)* is at most *(s + D)²/(xs)*. That expression is convex in *s*, so its maximum occurs at an endpoint. For *s ≥ K − D*, the bound *K(1 + D/s)/x* decreases. The final upper bound is the larger of *((x+D)/x)²* and *K²/[x(K−D)]*.

| Additional calibration | Upper bound on the occupied/vacant angular timing ratio |
|---|---:|
| The vacant science interval *v₀* lasts at least 1/37 turn | 5929/9 ≈ 658.78 |
| The two Y marks are at least 1/39 turn apart | 676 |

Either calibration would exclude the value above 687.5 required by the held spatial comparison on this apparatus. The journal does establish the order of the two marks. Assigning equal half-turns to their alternating sequence fits all the clocks. Keeping their relative phase free, **ratios 1 and 1,024 both reproduce all the same paid events**. The two timing accounts even keep the same phase for every clock on each preparation and the same P-to-landing elapsed time of 5/4 turns on both rings. The dates of events inside a clock interval remain free. This fifth motor strengthens the comparison and gives a specific transit to calibrate for it. The gravitational interpretation and the angular exclusion remain conditional.

Run `python3 -IBS read.py` to check both widths and replay the two accounts. Run `python3 -IB acquire.py` in the simulator environment to reproduce the complete archive.

A [returned timing payment](return_pilot/README.md) now checks the same O-to-Y door with all motors running. Under the tested uniform graduations the angular timing ratio is at most 2.7. [Nine different release phases](return_pilot/release_phases/README.md) still admit a ratio of 1,024 when positions inside each clock cycle are free.
