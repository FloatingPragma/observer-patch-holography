# When does the next payment reveal a stored difference?

After inspecting the [short windows](SHORT_PLAN.md), keep all
33 pairs. The first receiver who gets two payments in one arm and
three in the other can sometimes still make all three payments.
Compare that receiver's local books through settlement.

Starting just after the trigger, pair successive nonempty intakes
at this receiver by ordinal. Count only those followed by an issue
block of at most three. Require the first intake to differ by
the extra payment from 0. For later intakes require identical
incoming words until the first different issue count. Stop and
report a tie if the inputs differ first. Keep longer blocks and
loss of a comparison separate.

If the balance before that first intake is r units above the
retained one, predict the first visible extra outlet when total
missing payments on the ordinary side exceed r. Predict the
actual outlet from the paid sides. Compare entire books at
settlement separately. An intake index has no units of duration.
These are laboratory copies on level-indexed repair v0.1. The
final law remains open.
