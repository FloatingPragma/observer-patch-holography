# A ruler for an earlier trip must survive a later choice

**2b · Level-indexed repair v0.1, bounded Level 202, q97.**
Observer 16 has already received the return from 7 by U54.
If the two observers aim to price this trip from the records
available then, that reading must agree across continuations
chosen afterwards. This condition uses **no clock prices**.
The observers remain free to revise a retrospective estimate
when later records arrive.

The [native four-unit control](FOUR.md) is a direct example.
Keep the blank until U57, then pay 7 zero or one extra unit.
The original operation lists through the two returns agree.
The squared work length on 16–7 changes from **6/12 to 8/12**.
An estimate with the same centre on this prefix needs an error
allowance of at least 1/12 to cover both values. This tests a
price computed from the final totals on separate purchased
copies, each with the stated later grant.

## A test for every purchase from one to 4,095 units

Let F(x) be the vector of final issue counts with additional
grants x. Use u and v for a unit grant at 16 and 7 respectively.
Write D(x) = F(x)₁₆ − F(x)₇. The four counts in the
[work comparison](BOUND.md) give

    Kₙ(x) = D(x + n u) − D(x + n v) = 3 n Wₙ(x).

Here n units are purchased after U52 on separate copies.
Choose x only after the earlier comparison, for example after
the fifth subsequent direct reply from 33 on 16's blank.
On purchased copies use the same laboratory budget. Its timing
does not enter the final counts by the
[same-budget argument](BOUND.md#why-the-calculation-covers-every-positive-integer).
The experiment assumes the laboratory can make these later
grants. It assigns no new grants to the earlier blank.

For an integer q ≥ 2 consider the q choices
xᵢ = i n u + (q−1−i) n v, i = 0 through q−1. Summing Kₙ over
these choices cancels every intermediate D. Therefore

    Σᵢ Kₙ(xᵢ) = K_{qn}(0).

If the final price always agrees with its value without later
grants, the right side must equal q Kₙ(0). This gives a finite
test using only two sequences of purchases on the cleared
[original copies](payments.json.gz).

| Largest q tried | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Purchases still passing every equality | 529 | 110 | 29 | 7 | 2 | 1 | 0 |

At 234 units the test passes through seven. Eight times 464 is
3,712 and the measured count difference at 1,872 units is 3,713.
Thus at least one distribution of 1,638 later units changes the
answer. For **each** n tested, some later choice of at most
7n units shifts W by at least 1/(3n), since the numerators
are integers. The [replay](later.py) counts legal single-unit
continuations using the cleared hands and stocks. It does not
simulate every split or read any elapsed time.

## How much does a single later payment change?

On the same cleared opening, compare no later grant with one unit
at 7, 16, 33, 18, 35 or 52. The [integer replay](late_unit.py)
can put that unit first by the same final-count argument. Its
own issues cancel in the difference of the two purchases.
Among 4,095 bids, 4,026 have different estimates in this set.
The largest range of the seven numerators at any one bid is six.
Thus the range of squared length is at most **2/n** on this menu.
At 4,095 the numerator range is two. The exact disagreement can
be small. The bound concerns just these seven continuations.

## Larger purchases under arbitrary finite funding

There is an independent certificate up to **2,177,859,502**
units. It concerns the mathematical law with arbitrarily large
finite continuations. It gives no guarantee that the later grant
fits a particular implementation.

The [integer residual bound](BOUND.md#why-the-calculation-covers-every-positive-integer)
for this link gives |Wₘ(0) − R| ≤ 46/m. Repeating the same solve
on its exact residual twice more encloses 3R strictly between

    p/b = 1154227738/581596731
    r/d = 3167918027/1596262772

with margin greater than 10⁻¹⁹ on each side. The final check
uses integer arithmetic. Since rb − pd = 1, a fraction k/n
strictly inside would require

    n = d (b k − p n) + b (r n − d k) ≥ b + d.

For n below b + d, 3Wₙ(0) = Kₙ(0)/n therefore differs from
3R by more than 10⁻¹⁹. Choose a finite integer q with
qn > 138 × 10¹⁹. The residual bound puts 3W_{qn}(0) closer
than that. The sum identity then forces at least one change.

## What happens if the purchase grows?

The limiting squared length R does survive every such choice.
The bound holds with the same constant for any final hands and
stable stocks on this opening. Hence two preparations on this
graph differ by at most 92/n in this squared reading. Taking the
limit also loses **all** sensitivity of this ruler to source
funding on the same contacts. That limit alone cannot explain a
change in the two observers' range with source. A change in
their clock conversion or a cost measured before a stated
receipt would be a separate proposal.

Run `python3 -IB later.py` here. It prints the denominator
sum and the seven counts. This exclusion applies to the
terminal reading itself and any fixed one-to-one conversion
of it. A fixed continuation protocol, a measurement stopped
at the earlier event or a coarser detector has a different test.
The common physical calibration remains open.
