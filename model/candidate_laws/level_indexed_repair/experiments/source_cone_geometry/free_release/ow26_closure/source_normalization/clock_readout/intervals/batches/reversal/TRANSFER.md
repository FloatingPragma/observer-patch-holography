# Can the reversal survive without a pause?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.** Continue the [B and S comparison](PLAN.md) on direct A and direct C. The first experiment let the service stop before paying 4 and again before paying 12. Keep it running through both purchases.

## Which records trigger the grants?

After the pulse, give **28 units to W together**. Use one of the following controls to give one unit at 4. In all three cases give one unit at 12 when B takes its ninth receipt. Use the first committed intake reaching each threshold. Complete the intake, require an exact hit and never take the next service step before giving the corresponding unit. Require payments still outstanding at the two cuts. Count receipts since formation.

* Late trigger at the eighth receipt of …788107.
* Alternate trigger at the third receipt of …788122.
* Early control at B's eighth receipt.

The laboratory reads credits and makes the grants. No observer uses the number of service steps. The laboratory's actions supply no additional order in the clock test. A self-contained local mechanism for admitting the new units remains open.

## Selection and transfer

A search at width ten selected the first two triggers. I saw the original three reversals and the same complete pair of ordinary books with each of them. A related early control with a total of 27 lost the third reversal. A search with all units supplied up front found no such three reversals on the selected pair. That search was exploratory and incomplete.

Replay at widths 14 and 16, reversing traversal on the second. Keep signed books and both report lists. On separate copies first clear one, two, three, four or five single grants at W and give the balance through 28 together. Keep the triggers and target receipts fixed. These changes to the earlier grants are new. Record a missed threshold, a prior clearance or a lost reversal as a failure.

1. With either late trigger predict the ordinary books and reports of the forward trial in [the first experiment](books.json.gz) at B and S, including the three reversed comparisons. The two early reports should predict the later order as before.
2. With the early trigger predict the same ordinary books and the first two reversals. Expect the third comparison to lose the path from S's eleventh receipt to B's ninth on direct C.
3. Holding the preparation fixed, predict identical directed multiplicities throughout the W series and both later purchases combined. Compare with the [independent calibration](../../../read.py) cleared one unit at a time. The order and timing of individual deliveries need not be invariant.

These comparisons test a transfer on the same two preparations, with new funding histories. They do not calibrate proper time or establish the final law.
