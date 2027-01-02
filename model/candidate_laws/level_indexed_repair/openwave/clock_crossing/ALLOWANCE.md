# Can another observer count through the five gaps?

**2a and 2b · OW-27 · post-run test on bounded Level 202, aperture 1486.** On the [two clock histories](README.md), one can arrange an extra receipt at 38 while preserving the complete compact words of 19 and 40. With the original hands, **one** is also the largest possible net increase in working receipts **across all eight sites** if the two end books must keep their totals. A continuous supply of fresh receipt ticks cannot be added this way.

## What is held fixed

Keep the original six purchases, their sites, the contact list, starting hands and ordinary service. Add any finite number of positive unit grants at the six workers other than 19 and 40. Every working site keeps one resident and its next issue uses the next cyclic door. The collector absorbs without replying. At the final clearance require the issue and receipt totals at both ends to equal the respective controls. A stored mark, a grant and an issue are each distinct from a receipt.

The first bound below allows extra grants before, during or between purchases. It also applies to adaptive choices once their actual totals are fixed. The second comparison concerns **five specific gaps**. Let each original purchase clear, put optional grants between it and the next purchase, and clear those grants too. A gap is covered if some interior worker records at least one receipt from this intervention. The two ends stay quiet in a gap when neither receives there. Clearance is a laboratory cut. The records assign no duration to that cut.

## Why the final totals suffice for a bound

Treat the excess above one at each site as available to pay. Each payment follows a fixed list of destinations at its sender. For counting purposes a simultaneous batch can be issued one payment at a time, since no sender in a batch depends on a receipt from another sender in that batch. Delaying grants until their actual admission is also legal for counting with all funds available at the outset.

Take one complete legal clearing and a second legal sequence with the same total grants. If some worker were about to make the first issue beyond its clearing count, it would already have issued its whole clearing count and received at most its clearing credits. It would have no excess left. Thus this cannot happen. Applying the argument in both directions gives unique final issue counts, hence unique counts at every door. Clearance terminates here because infinite payment by one worker would propagate to all its neighbours and ultimately pay the collector infinitely often from finite funding.

Consequently one may **count** all original purchases first, then route each extra unit to collection from the resulting hands. This gives the change in totals and next hands. It does not replay the original ordering or packet values. Any extra receipt at 19 or 40 rules out that grant multiset and all its supersets. A grant at an end would itself increase its issue count, so the issue condition already excludes those grants.

After purchase six the original hands point to doors $(0,0,0,2,0,1,0,1)$ in order $(19,8,21,38,23,10,3,40)$. The next payments of 8 and 23 go to 19 and 40. Thus neither can pay again. The next payment of 3 goes to 8, excluding activity at 3. At 10 and 38 the first doors go to the collector, the second to 3 and 23 respectively. Each can pay at most once. At 21 the first two payments go to the collector and 38, the third to 8.

The ten allowed grant multisets including the empty one therefore have
$$
 g_{21}\in\{0,1,2\},\quad g_{38},g_{10}\in\{0,1\},\quad
 g_{21}+g_{38}\le 2
$$
with zero elsewhere. The sole possible net new working receipt is 21 to 38. If **only** final receipt counts must match and direct grants to the ends are allowed, two more units at 19 and one at 40 can go straight to collection. The same one-receipt bound holds.

## A positive reading and a control

On fresh copies after purchase four, give 21 two units together and let it clear. Its first payment goes to collection and its next to 38. Worker 38 receives once and pays the collector. Both marked and unmarked compact books at 19 and 40 agree byte for byte with their original concatenated books after all six purchases, on both priorities and both A and B. At the fifth clearance each end is already one receipt ahead. A **third** extra unit at 21 changes an end total even at final clearance.

On separate copies give one extra unit at 10 after purchase four. It runs through 3, 8 and 21 to collection. All three record receipts in the gap, yet **no** worker has a net increase in receipts after purchase six. Observer 40 gains one receipt by clearance five and loses that lead by clearance six. Thus a change in when a receipt arrives and a change in the final count require different tests. These interventions are computed follow-ups using the same service, separate from the archived trials. Matching endpoint words need not preserve the other workers' histories, carried pages or all causal comparisons.

## How many gaps could they cover?

For each hand setting the [reader](allowance.py) distributes every feasible extra grant multiset among the five gaps. At each purchase cut it first computes the effect of all **earlier** additions from that cut's original hands. It then routes the grants in the current gap from the adjusted hands. This uses the counting argument twice. It allows several purchases within one gap, since only totals within that gap enter the question. No clock readout independent of the payment books is assumed.

| Maximum number of gaps with a receipt | Original hands | Best among all 17 hand settings |
|---|---:|---:|
| Any interior worker, final end totals fixed | 3 | 5 |
| One fixed interior worker, final end totals fixed | 3 | 4 |
| Any interior worker, also keep both ends quiet in every gap | 3 | 4 |
| Any interior worker, quiet ends and unchanged totals after purchases 2, 4 and 6 | 2 | 4 |
| One fixed interior worker under those same conditions | 1 | 3 |
| Any interior worker, quiet ends and unchanged totals after each of the six purchases | 0 | 2 |

The first two lines allow the measuring device to disturb the ends within the gaps. With the original hands there is a short check on the last line. From the original hands after purchase five, a single extra at any of 21, 38 or 10 would reach an end. Those are the only possible sites under the final constraint. So no additions through purchase five can preserve both cuts. An addition in the fifth gap must then itself reach an end.

Across the 17 settings at either priority, the final count condition allows at most five extra units, fifteen net new working receipts in total and three at any single worker. Variant 14 allows no extra unit. The receipt-only relaxation allowing grants at the ends raises the funding limit to eight and leaves both receipt bounds unchanged. The gap table uses the original issue and receipt condition.

Run **python3 -IBS allowance.py**. It first regenerates all 204 sets of compact books, checking the archive digest and all 34 A/B comparisons. The printed columns give the variant, two lists of final bounds, the number of gap allocations and six coverage maxima. Each list of final bounds gives the number of allowed multisets including empty, largest grant count, largest sum of receipt increases and largest increase at one worker. The six coverage columns follow the rows of the table above.

This excludes a particular method of adding clock readings. This calculation covers the gaps between complete purchases. Quiet periods within a purchase remain a separate question. Using available earlier payments, changing the roster, moving some of the original funding or proposing a separate physical duration instrument would require other evidence. A measurement of gravitational clock dilation or of a light angle remains open.
