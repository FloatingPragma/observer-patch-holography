# Does the joint response move with a conserved sign?

**1 · Substrate.** Test [level-indexed repair v0.1](../../../../../SPEC.md)
on the complete Level 4 sphere with placement one. The final law
remains open. We selected this neighbourhood from the contact
equations and the prices before looking at its paid responses.
There is one free ternary coefficient per lane on this sphere.
Normalize the prices at registers 12 and 13 to +1. Test the
alternative relative calibrations separately.

Use the [two-input comparison](../JOINT.md) opposite collector
home 2452. All numbers in the table are register addresses.

| Role | Address | First door |
| --- | ---: | --- |
| First sender G | 4968 | 2 for input A, otherwise 1 |
| Second sender H | 4910 | 1 for input B, otherwise 0 |
| First arm X | 4975 | 2 |
| Second arm Y | 4907 | 0 |
| Junction J | 4972 | 1 |
| Near reader W | 4985 | 0 |
| Next reader F | 4962 | 0 |
| Third reader T | 4917 | 2 |
| Last reader R | 4918 | Free |

The junction pays X, W, Y in that order. W pays F last, F
pays T last and T pays R last. Each of these four transfers
from J to R is between registers at price +1. Start W and T
with one unit each and everyone else working with four.
No later grants, suppressions or extra marks. Test all four
settings of A and B on seeds 108141 and 108142, both receiving
priorities and independent work in both orders.

**2a · Observer measurements.** Predict a deficit of one at each
of W, F, T and R only with both inputs on. After local receipts
33, 33, 36 and 36 respectively finish three purchases and count
receipts up to the next issue. Require two instead of three,
with the missing payer the preceding register. Check that the
earlier records agree at each reader across the four inputs.
As controls restore the three spares at W alone, at T alone
and at both. The receiver with a spare should still register
the loss, but nobody farther along should do so at these
appointments. Preserve failures and ties.

**2b · Shared events.** Date J's three offers at credit 30.
Match all actual payments on the measured responses in the
two original books. At J we predict the loss of X for input A
and of Y for B. Calculate each difference of differences as
both minus A alone minus B alone plus neither. On J's
outgoing payments this should leave +1 to Y and −1 to W,
zero to X. The lost job should pass on that −1 to each
subsequent recipient until a spare absorbs it. Verify where
the compensating positive change goes, initially at Y, by
checking its next outgoing payments. With these turn choices
we expect it at J again on Y's response. State whether other
contributions are visible at the same readers.

A contrast across four openings is a comparison made by
observers with all four records. Require a second test before
calling either sign readable on a single unknown release.
No identification with electric charge is assumed.
