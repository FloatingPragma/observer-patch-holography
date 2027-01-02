# A comparison that cancels receiver offsets

**2a and 2b · bounded Level 202 q97 · Level-indexed repair v0.1.** A delay in recording a particular payer's arrival can change an interval whose ends have different payers. Choose intervals whose ends have the same payer and the same intake width. The first fifty [return tests](RETURNS.md) suggested the following comparison.

At 79 use only lifetime receipts 29 and 31. At each read the latest mark of 54. Call the difference $m$. Set $n=2$ if $m=4$, otherwise $n=1$. At receipt 22 of 110 predict a payment from 79 carrying mark $34+n$. Require the reading of 79 at 31 to precede the predicted event by the matched payment order. Compare the constant guess 35. Distinguish the marks reconstructed from signed books from direct registrations.

Under the [signed handling model](HANDLING.md), allowing a further stable dating offset by receiver and last payer, predict
$$
[29,31]_{79}=(2+n)r,\qquad [31,33]_{79}=5r,\qquad [6,10]_{145}=9r,\qquad [21,24]_{108}=4r
$$
for one positive unit $r$ in a purchase. Test each in units of the model's single-width round from 0 to 5. Require equal endpoint widths of one and the same final payer for each interval. Separately test the predicted length of a directed path of first-service payments from 79[29] to 79[31], $2(2+n)$ arrows. Count failure to find a path or a missing endpoint as a miss. A service transition is an order fact.

## Out-of-sample comparison

Use the [132 two-buyer purchases](../../../../../openRSI/switch/transit/intake/pulse/README.md) at ordinary priority, already archived. Omit only the six duplicated purchases, those with both extra buyers among 0, 5 and 14 on each opening. Score every remaining purchase, including departures from the selected local word. These are existing records with targets hidden from this analysis until the rule was fixed. No refit or new sample claim.
