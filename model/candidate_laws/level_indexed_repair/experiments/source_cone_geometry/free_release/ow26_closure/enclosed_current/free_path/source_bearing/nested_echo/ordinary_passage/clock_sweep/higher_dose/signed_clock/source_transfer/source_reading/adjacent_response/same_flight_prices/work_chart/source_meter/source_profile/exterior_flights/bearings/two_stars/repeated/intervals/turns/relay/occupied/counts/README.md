# Can 7 and 16 price every operation the same way through settlement?

**2a and 2b · Bounded Level 202, seed 1477.** On both short
[occupied releases](../README.md) a later exchange reverses which
observer encloses the other's interval. No two clocks can assign a
fixed positive duration to each completed operation code throughout
these books. The observers can use different prices. The result
requires an additive comparison of their durations in common units,
with positive time along each matched payment.

## Two enclosures

Number operations from one after the cut. An arrow is a payment,
and < is local order. Follow these paths on the (3,3,0) source and
its routed replacement.

    7.440 → 16.435 < 16.440 → 7.443

    16.1182 → 33.1061 < 33.1064 → 52.985 < 52.986 → 35.1052
      < 35.1053 → 18.1152 < 18.1155 → 7.1195 < 7.1198 → 0.945
      < 0.948 → 5.803 < 5.804 → 14.823 < 14.824 → 29.995
      < 29.998 → 16.1185

Charge each gap to the operation that ends it. Omitting the starting
code, the first path requires 7's **204** to last longer than 16's
**45012**. The second requires 16's **524** to last longer than
7's **240**. Fixed prices make the two spans at 7 equal. At 16 the
first span would cost the second plus two issues, codes 0 and 1.
That contradicts both comparisons taken together.

The first path starts at the end of the 73 full turns at 7. Its
next intake is incomplete. The later windows also contain incomplete
groups. The contradiction tests keeping both price lists through
settlement. It leaves prices on the fully occupied turns alone open.

## Two positive clocks still fit the first reply

Give 7's operation j the date 8(j−2) through operation 440. Leave its
later prices free. Give 16's reply at operation 2 the date 24 and
use either list below at 16 throughout the release. Dates are in
arbitrary common units.

| Prices for codes 0 through 5 at 16 | First receipt at 16 | Wait to reply | Wait / turn |
|---|---:|---:|---:|
| 1, 1, 16, 28, 1, 1 | 8 | 16 | 1/3 |
| 3, 3, 8, 28, 3, 3 | 16 | 8 | 1/6 |

Both give 48 from 16.2 to 16.8. Both place the call at 7.2 and
the return at 7.6 exactly 32 units apart. The [replay](read.py)
extends each assignment to all operations and 36,954 matched
deliveries per preparation with strict order.

A passive pointer turning π/48 radians per price unit would make a
half turn in both cases. Its angle during the wait would be π/3
or π/6. The prices already decide that angle. A pointer updated
by those prices supplies no independent measurement of the wait.

Run `python3 -IBS read.py` here on the [original archive](../books.json.gz).
