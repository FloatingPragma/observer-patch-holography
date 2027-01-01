# Can Y place its own receipts between two intake events at F?

**2a and 2b · Forecast for level-indexed repair v0.1.** The final law remains open. Use the same two bounded Level 202 placements and opening as the [two changes in funding](../README.md). On a copy receiving a mark m from H, Y predicts both the number of receipts from P and the number from D at F just before F issues that very payment. Y receives no issue labels. At F use the doors and ordinals on its book to check both predictions. Match the issues to the respective reader books.

## Existing measurements

The 16 ordinary +56 controls, eight releases with one extra payment and four releases with opposing moves are calibration data. Between the 29th and 93rd P contacts at F, the single integer

    floor(52 (m + 10) / 113)

gives both answers on every marked receipt in these windows. The formula maximizes the minimum distance from the edges of the observed slots over affine functions of m. The numbers were selected from these data. Where the P and D issues have a steady period and the two legs of each delivery have stable durations, Y thereby has a ruler for a change in the wait at F. Both conditions are timing premises.

## Before extending the releases

Keep the same two placements and all eight two-letter preparations. Increase the grant at P after 28 from 56 to 112. Withhold all later observations past the calibration window and run to settlement. Score all F issues to Y after receiving between 93 and 156 payments inclusive from P. Expect 48 per release because the fast branch has a period of four groups and pays Y three times. Apply the same integer formula without identifying the placement or preparation. A single wrong prediction rejects its unrestricted continuation. Test whether any change of slope and intercept could fit both windows and keep the original misses.

A second prediction uses an independent calibration from H. On each placement run just FS with the new grant. At H count the intake credits at each close before H's next three issues. Send the resulting scale to Y once. Read m as the credit of a close and predict one more than the ordinal of that close. The rationale is that while P is fully funded it transmits H's preceding close, and H's other two incoming streams may stay unchanged. Test all seven other preparations on each placement without their H readings. A missing or ambiguous close counts as a failure. Compare the clocks on every held-out receipt. The scaling table is calibration data. Neither rule directly measures proper time.

## A test on a single release after extending the controls

The fixed rule missed 254 of 768. H's calibration read all 672 reserved payments across the other preparations. Combining an older double move and a new control on the second placement gave a test of every affine combination of Y's receipt count and H mark.

Now repeat both double moves from the original echo comparison on both placements with 112 at P after 28. Keep the extra doses of 1, 7 and 1 at F. Do not update either calibration. Predict H's existing FS calibration at each placement will date every Y receipt with 93 through 156 deposits from P, equally for deposits from D. On the second placement the following triples (Y ordinal, H mark, preceding P deposits at F) should now coexist in **each** release.

    (23,55,29) (48,127,63) (69,177,86) (71,185,89) (120,328,154)

The first four entries use the old double moves. The last extrapolates 51 payments to Y over 68 groups from the third entry. The H mark is from the new ordinary calibration. That extrapolation could fail if the restored branch changes phase or H acquires another mark. If the five triples occur, no affine combination can put all the receipts strictly in their corresponding unit intervals. For coefficients a,b on the two readings, the first two require 25a+72b>33. Entries two and four require 23a+58b<27. Entries three and five require 51a+151b<69. The last expression twice plus the preceding one equals five times the first expression. This test assumes steady launches, constant flight on each of the two links and positive local gaps at F.

## A late move reserved for the wait at F

In the twenty longer releases we examined the number of receipts F registers after taking a payment from P and before next paying Y. For P deposits 93 through 154 the answer was one plus twice the number of missed groups on the first placement, and twice that number on the second. The recipient can identify the missed group from the jumps of its calibrated readings. The following test keeps that calibration unchanged.

Move all three extra doses at F forward by 32 P contacts. The new dates are 97, 101, 114 against 98, 101, 113. Use VS and FS on the respective placements and keep 112 at P after 28. Run through settlement in both enumeration orders.

* At Y use only the delivered marks and the previously fixed scale. For each k from 93 through 154 take the first decoded slot at least k, subtract k, and use the rule above. Predict all 248 counts of receipts at F. If a slot is missed, F receives from both P and D before paying Y and expects no leaf reply. An extra input from Y could break the rule.
* After P deposit 99 predict the longer wait on the first schedule, after 115 the longer wait on the second. The long and short gaps from P receipt to Y issue should differ by two receipts and four local operations, including the final issue. Check both P and D as senders.
* The two schedules should agree on every unmarked book outside F and H's full registration. At Y predict that only receipts 75 and 90 change their marks. For the first placement expect 204 versus 207, then 242 versus 239. For the second expect 204 versus 206, then 241 versus 239. These numbers come from the FS scale. This prediction uses the four-group fast response and the 24 extra leaf payments in 32 groups.

## A late payment before the next appointment

**2a and 2b · Level-indexed repair v0.1.** How much of the next payment must a clock read if it is to preserve a scheduled launch? A clock which predicts the next gap from the entire local past has to predict the same gap from identical books. Even knowing that the next event is a receipt may leave two options.

Use the original FS opening with 112 at P after 28. For each q in 95, 111, 127 and 135, release one additional unit at F after either q−1 or q instead of the two-move experiment. No other change. These choices use the FS controls already seen. The following predictions precede the new paired releases. Repeat both enumeration orders and check the matching books through settlement.

* On the first placement F's group q should pay Y and D. With the earlier unit it should then also pay P. P's full word up to its receipt from H in that group should be identical. Expect next a receipt from F (5) or the first issue of the next triple (0).
* On the second placement expect F to pay Y and P, adding D if advanced. D's word should agree through the first receipt after its qth triple. Expect next a receipt from F (4) or the next issue (0) for 95 and 127. For 111 and 135 expect 4 or another receipt (5). Check the sender of 5 for the same issue on both releases.
* Apply the previous FS reading at Y unchanged, including beyond the intervention. A shifted mark need not mean a shifted count of P deposits.

Use strict order and compare durations only on explicit hypotheses. In particular test the hypothesis that the interval between consecutive first issues of a funded triple transfers between the two releases. For the other receipt also check whether its sender has identical records up to the matching issue. Neither same words nor a grant date establishes a physical rate. An observed delay of one additional credit is different from the elapsed time between the two operations.

## Transfer to Bernhard's payment source

After the gap tests, use [the source experiments](../../../orbit/source/README.md) at bac1e10968. Their two placements have the same contacts. P starts with 321. The source program changes the grants and the second registered reader. The following predictions use the acquisition and detector descriptions before scoring these archives.

Keep the FS calibration from this directory. For each of the 256 original releases read F's local book. Count the P arrivals up to each payment to Y. From 29 through 156 predict H's mark at Y by looking up the preceding close on the FS scale. Independently test the 32 slow releases using S instead of F and X instead of Y. Each payment at S to X in the same window should carry the same function of the number of P arrivals at S. Check for extra readings that would be dated in this window. A missing mark, an extra one or any error in the count fails the transfer.

In both sets repeat the three timing assignments from the extended comparison. Include every F operation on the interval used by its local rule, even when X is the registered reader. Try to satisfy all delivered payments at once on each record. These are compatibility tests. A clock in seconds would need an independent physical calibration.
