# Can 110 forecast its next return?

**2a and 2b · bounded Level 202 q97 · Level-indexed repair v0.1.** On the [first nine purchases](COMPARISON.md) the two failures of the equal-duration forecast share an earlier reading. At lifetime receipt 21, the latest report from 33 at 110 is 77 in those two cases and 80 in the other seven. The next report from 79 at 110 is 36 or 35 respectively, by matching the payment paths. This suggested the following test.

## Freeze the rule before the next purchases

At receipt 21 of 110 set $n=2$ if the latest mark from 33 is 77 and $n=1$ otherwise. Report any mark outside 77 and 80. Predict the following four outcomes.

* At receipt 22, observer 110 will hear from 79 with a mark of $34+n$. Test against the constant guess 35.
* After receiving 110's payment, observer 79 will pay 110 back in the same service for $n=1$. For $n=2$ it will take another intake before paying 110. Count the number of intakes from the one containing this payment to the one funding the reply, inclusive.
* At 33, receipts 86 and 87 will be separate for $n=1$ and in one intake for $n=2$. Check that receipt 21 at 110 precedes receipt 87 at 33 by the payment order.
* Assuming the same [width-dependent delays](HANDLING.md), the gap from 21 to 22 at 110 will be forced to equal $n$ times the gap from 19 to 20 at 145 and $n$ times the gap from 7 to 8 at 186. Test both. Check that the endpoints are closes of equal width and that the comparison follows from the records in that purchase alone.

Keep the cut and transfer from 46 to 14. Add three more units on A and two on B in every multiset from 0, 5 and 14. Score all sixteen, with both priorities at 27. Misses include missing endpoints and changes of payer on the predicted reply. Use matched registrations 110 with 33, 110 with 79, and 186 with 145. Require identical words across registrations and both traversal orders. The registrations are separate experiments. The earlier reading alone must supply the forecast. Results on the first nine purchases are discovery data.
