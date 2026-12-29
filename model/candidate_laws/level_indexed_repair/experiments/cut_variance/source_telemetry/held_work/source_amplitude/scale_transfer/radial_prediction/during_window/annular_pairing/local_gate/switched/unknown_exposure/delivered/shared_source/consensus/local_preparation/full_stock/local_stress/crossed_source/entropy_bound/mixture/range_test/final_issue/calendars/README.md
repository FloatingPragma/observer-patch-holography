# Can observer 45 tell travel time from time spent waiting at 66?

Observer 45 sends a request to 66. Observer 66 records it, makes a payment back, and 45 records the reply. On two prepared copies of the bounded Level 202 opening 1500, 45 counts three ticks on one and two ticks on the other. Observer 66 counts two ticks between receiving and replying on both. Each tick in this detector is a receipt on its owner's clock. A payment can be issued between receipts.

The following dates give one possible description of the **same seventh exchange** after the 96-launch survey. The unit is the interval between successive receipts at 45, set to one for this comparison. The fractional dates are reconstructed examples. The four ticket identities and their order are measured.

| Placement | 45 sends | 66 receives | 66 issues reply | 45 receives | Outward + return | Wait at 66 in 45’s units |
|---|---:|---:|---:|---:|---:|---:|
| 10 | 1971.25 | 1971.75 | 1973.50 | 1974 | 0.5 + 0.5 | 1.75 |
| 11 | 1971.25 | 1971.75 | 1972.50 | 1973 | 0.5 + 0.5 | 0.75 |

Every local journal entry and every matched payment can be assigned a date in strictly increasing causal order with these four readings fixed. The [transfer test](transfer/README.md) also holds both observers’ receipt calendars common across preparations. With those very same receipt calibrations, 66 can also issue at 1972.50 on both runs. Both waits then take 0.75, and the return leg takes 1.5 on placement 10 and 0.5 on placement 11. A record locating the issue on placement 10 relative to 45’s receipt 1973 would distinguish these two explanations. The clock owners keep their own origins. This calendar is a way to compare their journals. A physical distance would require a calibrated signal and a way to determine the time spent at the responder between receipt and issue. Repeating the range to an independently identified released body, with bearings supplied by other observers, would test motion.

### Which event happened first?

Observers can answer a sharper question by comparing ticket identities. On placement 10, 30 received a particular payment from 15 before 45 received the seventh reply from 66. On 11, 45 received that same numbered reply first. The [bilateral chains](transfer/third_clock/README.md) establish each order from the participating journals. A [held test on six fresh runs](held/README.md) predicts the order change when the survey passes launch 94, even with that launch’s last payment withheld. These results make a timing difference independently detectable in the causal order. They leave the two travel-time accounts above available on the original records.

### What follows just from the paid order?

We use the existing [full probe records](../../range-books.json.gz) from three cuts, two preparations and two reply settings. We retain the order of every word in each local book and pair each directed issue with its receipt by its place on that door and its payload. Absorbed payments have no later observer receipt here. Paths outside the recorded window impose no constraint in this calculation. For each receipt j of 66, write T(j) for a possible date on 45’s calendar. If 45’s receipt a precedes j, then a ≤ T(j). If j precedes 45’s receipt b, then T(j) ≤ b.

Suppose every successive difference in T lies between l and u. Given a lower constraint a ≤ T(j) and an upper constraint T(k) ≤ b, a later k forces l ≤ (b−a)/(k−j). An earlier k forces u ≥ (a−b)/(j−k). These constraints suffice for weak order. For a date t take the maximum over all lower anchors of a + l(t−j) when t ≥ j and a + u(t−j) otherwise. This function obeys the step bounds and every upper anchor. The finite order then extends to the other words. Strictly positive separation of successive events makes the sharp endpoints limiting values.

| Ordinary reply after 96 launches | Relative rates allowed using other routes alone, strict order | Least possible ratio of longest to shortest 66 tick using all contacts, as a limit |
|---|---|---:|
| 10 | 1 < rate < 5/4 | 3/2 |
| 11 | 1 < rate < 6/5 | 2 |

The other-route analysis discards the direct 45–66 ticket links while preserving the recorded journals. It is an independent set of timing constraints on the same runs. Across all twelve records, the direct tickets alone already exclude a constant relative receipt rate. For example, on placement 11 two ticks at 66 enclose four ticks at 45, while another single tick at 66 fits inside a single tick at 45. A constant change of units cannot satisfy both. This measures variation in receipt intervals under the stated comparison. Assigning that variation to gravity requires another physical premise. [All clock brackets](calendars.json) · [Independent audit](audit.json)

### How tightly do the records bound the two signal legs?

With only 45’s receipt dates fixed, the sum of the two travel times can lie strictly between 0 and 3 on placement 10 and strictly between 0 and 2 on placement 11. To get the bounds, place each of the four actual words between the latest preceding and earliest following 45 receipts. Optimize the sum of the two leg durations with these brackets and their causal order. Both weak endpoints admit complete calendars. The example in the table has strictly positive elapsed time on every arrow. Convex combinations with that example realize each interior sum with strict order. Exactly zero would place both issues at their remote receipts. The upper endpoint would place the issue at 45 on its previous receipt. Both require ties. [Event brackets and examples](transit.json) · [Finite algebra](EchoBounds.lean)

Run `python3 -ISB read.py` and `python3 -ISB transit.py` in this directory for the original books and the four-event test. The independent reader `python3 -IB audit.py` uses SciPy, recovers the topology from the original opening, checks forward and backward causal paths, and verifies the strict bounds using difference constraints. The [one-payment control](../paid_source/README.md) gives two equal local work readings with different echo dates. The [prefix experiment](../prefixes/README.md) identifies the individual service choices that change the reply.
