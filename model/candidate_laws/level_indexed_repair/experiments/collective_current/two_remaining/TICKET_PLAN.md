# Which ticket reached the other receiver?

**2a and 2b · Level-indexed repair v0.1.** On Level 1, keep the same
opening settings as [the return at 67](CLOCK.md). Give every directed
contact a separate positive delay for each pair of **exact payer
lists** at its ends. Test what survives this change. A physical
proper time and the final law remain open.

## Calibration

The example on seed 2942 is exploratory. Its two meetings at 67
had different payers. Look one payment out, at 70 and 76, and one
payment back, at 106. At each of these stations the endpoints have
the same payer. Compare with other occurrences of the same journal
word. Check both the weaker assumption of fixed delays per width
pair within 2942 and the new payer test. For the latter, calibrate
on five other complete settlements, seeds 2966 to 2982 in steps of
four. We chose the number after looking at coverage on 2942.
Require delays to repeat across those openings and the test opening.
Use only contacts certified from the calibration runs.

## Held comparison

Use eight further whole spheres, seeds 2986 to 3014 in steps of
four. All use stock four, placement one, reversed priority and
backwards traversal. Repeat acquisition with forward traversal.
No grants follow the opening. Use each pair of neighbours of 67,
smaller address first. Give each working station except 67 to the
nearer of the two in the contact graph with 67 removed. Break a
tie in favour of the smaller address. Each panel sees only its
own books after calibration.

The sender announces which two tickets start the comparison.
For every intake payer list at 67 take the first dispatch to
both neighbours after such an intake as the start. Use each later
such dispatch as a query. Only the first receiver gets its target
ticket number. Have its panel predict the elapsed interval between
its two receipts where the endpoint payer lists agree and a path
of calibrated contacts connects them.

Ask the second panel to locate the corresponding receipt by that
interval. It can search all later receipts from 67 with the same
intake payers as at the start. It receives no target ordinal.
Score the prediction against the sender's withheld second ticket.
Keep cases with a changed payer list or missing path separate.
A located ticket is certified on the domain where the target
repeats the starting payer list and is connected. Count how often
a different ticket would also look possible from the payer list
alone. Compare using changes in the two local credit counts instead.
Keep wrong guesses and abstentions outside the certified domain.

This tests a correspondence within recorded traffic. The sender
provides the pairings for scoring. Contact dates are in units of
a calibrated round trip. A match does not establish that physical
clocks must use these dates.
