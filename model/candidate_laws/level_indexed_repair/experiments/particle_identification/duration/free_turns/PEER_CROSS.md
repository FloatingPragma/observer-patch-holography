# Can the observers bound a return without a launch signal?

**Yes, under repeatable local delays.** Observer 52 hears 33, pays 79 and hears 79. Call the receipts X and Y. On the [68-transfer work flight](PEER_SCALE.md#keeping-the-whole-paid-preparation) the interval between them is strictly between 12 and 19 calibrated increments, including handling. The earlier upper limit of 14 used two externally ordered purchases. Here every purchase is made at opening. The wider limits are sharp for these comparisons.

This is level-indexed repair v0.1, bounded Level 202, q97, seed 1477. We still supply the preparation, grant settings and the repeatability rule below. The final law, proper time and rest mass remain open.

## 1 · What changed at the fork?

On each copy of the settled account, pay for the first exits, then fund 178 and 102 once each. The [first eight releases](peer_cross.json.gz) missed the fork. The setting for the return at 102 took precedence over its first payment. It paid 137 first. We kept these records and [specified the correction](PEER_CROSS_PLAN.md) before repeating the test.

In the [repeat](peer_paired.json.gz), 102 first paid 139. Observer 139 heard 102 and 178 and paid 102 and 106. There was no later intervention. Both orders of service gave identical journals.

## 2a · What the listeners predicted

Start both paths at the first receipt at 139 from 102. Follow the payments by contact and occurrence. One path goes through 102 and the other through 106. End both on the same receipt of a payment from 9 or 3. No two incoming receipts need the same date.

| Release | Route through 102 | Return setting at 52 | Opening at the meeting |
|---|---|---:|---|
| AA | 33 to 18 | 1 | 9 heard 2 and 18, then paid 20 |
| BB | 29 to 0 | absent | 3 heard 0 and 10, then paid 8 |
| AB | 33 to 18, then 29 to 0 | 1 | 3 heard 0 and 10, then paid 8 |
| BA | 29 to 0, then 33 to 18 | 1 | 9 heard 2 and 18, then paid 20 |
| AA2 | 33 to 18 | 2 | 9 heard 2 and 18, then paid 20 |
| AA7 | 33 to 18 | 7 | 9 heard 2 and 18, then paid 20 |

AB and BA connect the two routes through 7 and 16. All six meetings occurred. Exchanging only the route through 106 between AA and AA2 broke both meetings as predicted. Observer 9 heard 18, paid 20 and heard 2 in the first control. It heard 2, paid 20 and heard 18 in the second.

## 2b · Where the positive unit comes from

For each passage from one receipt to the next along a payment path use the [full local comparison](PEER_MEMORY_PLAN.md) at both ends. Include the paid setup word, local purchases, the ordered history up to each mark, the intake groups and the position of the issue. Assume a common additive time scale with positive delays that repeat for identical descriptions. The [24 untriggered calibration meetings](PEER_SCALE.md#keeping-the-whole-paid-preparation) give \(T_n=T_1+(n-1)g\) for the thirteen returns from X to Y. This step uses no sign for g.

Add the path durations in AA, AB and BA and subtract those in BB, AA2 and AA7. The result is the same on both sides because each meeting shares its start and finish.

* On the side through 106 every delay cancels.
* On the side through 102 the result is \(3T_1-T_2-T_7+H\). The twelve terms of H follow the consecutive triples in the list below. For example, the first is the delay from 52 hearing 79 to 35 hearing 52.

~~~text
79  52  35  18  7  16  29  14  5  0  7  16  33  52
~~~

These are passages across releases. No single payment went around this list. Each term is strictly positive. Substitution gives

\[
 7g=T_1+H>0,\qquad 0<T_1<7g,\qquad 12g<T_{13}<19g .
\]

Only the calibration releases enter the equations. Every label on the return of the separately funded [work flight](peer_memory.json.gz) matches setting 13. No work price, scheduler date or conversion to seconds enters the calculation.

## How much of the interval is travel?

**Any fraction strictly between zero and one is compatible with these records.** This result uses the 83 releases below, including the misses. It holds even with one constant transit time on every contact. Two choices can agree on the date of every receipt and disagree about the dates of issues. The timing comparisons include handling.

Use the 27 untriggered releases from the [paid setup](PEER_MEMORY_PLAN.md) and the four crossing archives (8, 8, 8 and 32 releases). Only the ordered journals after each opening supply time inequalities. The earlier paid words still distinguish labels. The price tests on separate copies supply no timing assumptions.

1. For each delivery e take the integer label \(k_e\) from the [order check](PEER_SCALE.md#why-the-interval-cannot-be-narrowed-from-these-comparisons). It never decreases along a local word. It increases by one along every timed passage. Equal labels on adjacent entries occur only for two issues or two receipts.
2. Whenever two consecutive local entries have equal labels, require the directed contact of the second to have greater height than the first. Pool the requirements across all releases. They have no cycle. The longest chain has two steps. The [reader](peer_cross_read.py) assigns each contact the length h of the longest chain ending there, zero if there is none.
3. Choose a transit time \(0<t<1\) and \(0<d<(1-t)/2\). Date a receipt by \(k_e+d h_e\) and its issue by \(k_e+d h_e-t\). At equal labels the heights give strict order. Otherwise the margin is at least \(1-2d-t>0\). Each receipt follows its issue. Each of the 10,492 timed passages takes \(1+d(h_{\rm out}-h_{\rm in})\). Even the three stations alone determine this value, so every required repeat agrees. Subtracting t leaves positive handling.

Both endpoint contacts at 52 and its first issue to 79 have height zero. Thus \(T_n=2n\), \(g=2\), and the work return takes 26. The 26 transmissions account for \(26t\) of it. For any two choices of t use the same d small enough for both. With \(d=0.001\) the checker compares \(t=0.003\) and \(t=0.997\) on every entry. The delay from X to the issue at 52 is 0.997 in the first case and 0.003 in the second.

This is a construction of compatible dates. No integer label measures time. In particular, even exact repeatability and a common transit rate cannot separate travel from handling here. An independent measurement of the interval from X to the issue would distinguish these examples.

## How much repeatability is needed?

**A bound on absolute drift gives a finite error.** Allow any two passages with the same label to differ by at most \(\epsilon\). On the calibration releases 13/8/4 and 1/0/0 take the difference between their X to Y intervals and divide by twelve. Call this \(g_*\). With exact repeatability it equals g. For the work flight W the [integer calculation](peer_cross_read.py) gives

\[
 12g_*-26\epsilon < W < 19g_*+\frac{4508}{12}\epsilon .
\]

The lower limit pairs the 26 passages on the work flight with the long calibration return. The short calibration return is positive. For the upper limit start with \(12W-228g_*\). Add the zero differences between paths at the meetings with the integer weights in `certificate`. First combine coefficients on each actual passage within its own release. Then pair occurrences of the same label with opposite signs across releases. The 4,508 pairs cost at most \(4{,}508\epsilon\) in all. Twelve labels retain strictly negative coefficients. This is a sufficient allowance. The experiment supplies no value for \(\epsilon\).

**Percentage drift alone can lose the upper limit.** The following constructions check every local order and matched delay in the comparison. They use possible dates, never measured times.

1. With only the earlier untriggered trials, postpone Y and the first receipt at 16 from 29 wherever present. Postpone every receipt forced later by local order or payment. The same shift on this set increases each return equally and preserves all matched delays across copies in the sense that their changes agree. Thus g stays fixed while W can grow without limit.
2. With the crossing trials added, the same change breaks repeatability only on two labels for the passage from 10 hearing 25 to 3 hearing 10. A second shift increases all passage delays ending on payments from 139 to 102 or from 10 to 3 by a common amount. All others stay fixed. It changes no return at 52. By making the second shift large enough, the first shift can be arbitrarily large at arbitrarily small fractional disagreement on those two labels.
3. For exact matches the [earlier lower limit](PEER_SCALE.md#why-the-interval-cannot-be-narrowed-from-these-comparisons) survives. To approach the upper limit add a positive multiple of the shifts in `COST` to the strict dates. The reader checks that a consistent assignment exists for all orders and that each \(T_n\) increases by \(6+n\) per multiple. Hence g increases by one and W by nineteen. Neither endpoint can be improved using the stated measurements and assumptions.

The next comparison needs an independent limit on delays or their absolute variation. Identical replay journals alone do not measure drift.

## Can a second instrument avoid the suspect contact?

**Two changes of apparatus recover the same limits.** The [first change](peer_bypass.json.gz) keeps the fork at 139 but moves both meetings. The [second](peer_second.json.gz) also moves the fork to 73 and repeats the 24 calibrations. Both follow the [predictions](PEER_CROSS_PLAN.md#repeat-without-timing-the-contact-between-10-and-3).

* In both versions 2 heard 1 and 9 before paying 11 on AA, BA, AA2 and AA7. On AB and BB, 21 heard 8 and 38 before paying 36. Both controls at 2 put the payment between the two receipts, in opposite orders as predicted.
* At the new fork 73 heard 50 and 102 and paid both in that order. On the new calibration, 221 heard 176 and 270. All thirteen return descriptions at 52 matched the first calibration term by term. The new comparison uses no timed passage across 10 and 3 or across 139 and 106, in either direction. Some of these stations still participate in the experiment.

**The instruments still share a vulnerability.** The proof of both limits survives all the new records. The construction for percentage drift also survives, with a different contact. To check it, use the postponement in step 1 above. In crossing trials containing Y also postpone the first receipt on the indicated payment and everything forced later. For the common increase in step 2 use the two indicated payments on crossing trials only. Check both changes against every matched passage, including both misses and the failed first setup.

| Trials included with the calibration and work flight | Extra receipt to postpone | Payments whose delays increase together | Where matched delays can differ |
|---|---|---|---|
| Both pairs of meetings at the first fork | 139 to 106 | 139 to 106 and 139 to 102 | 139 to 106 |
| Both forks and both calibrations | 25 to 10 | 25 to 10 and 104 to 75 | 25 to 10 |

The last comparison leaves two mismatched labels, both on the same payment from 25 to 10. For any proposed fractional tolerance, choose the common increase much larger than the postponement divided by that tolerance. The difference between copies then fits the tolerance while the work interval can exceed any fixed multiple of g. This describes possible clocks, without asserting that such drift actually occurs.

**Which contacts would need checking?** Intersect the actual paths on each side across all eighteen successful meetings. Thirteen directed payments occur on their respective sides every time.

| Side | Directed payments common to every meeting |
|---|---|
| Through 102 | 139 to 102, 102 to 137, 137 to 104, 104 to 141, 141 to 104, 104 to 75 |
| Through 106 | 106 to 143, 143 to 174, 71 to 46, 46 to 27, 27 to 12, 12 to 25, 25 to 10 |

**Any one of the thirteen suffices to lose the upper limit.** The checker tests each payment separately. For a payment on the side through 106, postpone its first receipt in crossing trials with Y. For a payment on the side through 102, postpone the first receipt from 25 at 10 in those trials. On crossing trials without Y increase delays on the chosen payment and on 25 to 10 by one unit instead. Retain the original postponement on the calibration and work trials.

For each choice the reader checks that all mismatched labels occur on the chosen payment alone. The function `common_contacts` constructs one further shift with positive increases for every such label, equal on matched occurrences, and zero on every timed return at 52. This gives the same arbitrarily small percentage discrepancy as above. These thirteen individual failures concern the limits of this comparison. The test does not classify contacts used in only some meetings.

## Replay

Run `python -IBS peer_cross_read.py` to check the pinned journals and both limits. The [independent test](../../../../test_clocked_target.py) follows each payment forward from the fork and checks the twelve surviving terms. With the native dependencies run `python -IB peer_cross.py` and `python -IB peer_cross.py --paired` to reproduce the original and corrected records in both service orders. Repeat with `--bypass` and `--second` for the two changes of apparatus.
