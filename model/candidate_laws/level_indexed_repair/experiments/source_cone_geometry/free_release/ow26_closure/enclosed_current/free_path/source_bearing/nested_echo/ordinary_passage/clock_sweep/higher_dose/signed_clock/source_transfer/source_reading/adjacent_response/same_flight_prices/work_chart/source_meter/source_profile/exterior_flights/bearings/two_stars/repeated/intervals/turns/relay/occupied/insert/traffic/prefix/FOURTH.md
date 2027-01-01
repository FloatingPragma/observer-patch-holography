# A fourth observer breaks the steady comparison

**2a and 2b · Original [funded q97 histories](../README.md).**
The [three local readings](COMMON.md) can coexist with a constant
flight duration on each contact. Giving the same kind of reading
to observer 35 fails, even if we free every flight duration and
keep only its constancy on each of two directed contacts.

## The middle pair changes order

In both short preparations 52 pays 33 and 35 in the order below.
The middle pair goes the other way. Every target entry is the
second receipt in an intake of three. The [reader](reversal.py)
matches each door and ordinal. Numbers in the first two columns
are local operation numbers after the cut. The last two columns
give the observers' receipt clocks.

| From 52 to 33 | From 52 to 35 | Clock at 33 | Clock at 35 |
|---|---|---:|---:|
| 120 → 128 | 122 → 135 | 107 | 96 |
| 184 → 195 | 183 → 202 | 138 | 127 |
| 246 → 262 | 248 → 269 | 169 | 158 |

On Late subtract one from the operation numbers at 33. All
clock readings stay the same. Each reader receives 31 and
issues 36 between successive marks. The previous four operations
and the following five also agree across that reader's three
marks. At 33 these are the second receipts of intakes 22, 34
and 46, inside the interval calibrated in the three-reader test.

## What the reversal forces

In any additive comparison write Xᵢ for the date at 35 minus
the date at 33 in row i, starting at zero. Write Dᵢ for flight
from 52 to 35 minus flight from 52 to 33 in that row. Let gᵢ
be the positive gap between the corresponding issues on 52's
own clock expressed in the comparison units. Strict local order
alone gives

    X₀ = D₀ + g₀,     X₁ = D₁ − g₁,     X₂ = D₂ + g₂.

If the flight difference is constant, the middle X lies
strictly below the mean of the outer two. But any separate
fixed affine readings of receipts and issues at both observers
put it exactly at the mean. Corrections that are fixed for the
same position within the intake, the same local ten operations
or the same change in stock preserve that equality. Different
origins, rates and unknown waits cannot repair it.

If those clock readings are exact, **the middle relative flight
must exceed the mean of the outer two** by g₁ + (g₀+g₂)/2.
A minimum separation h between consecutive issues at 52 would
make this at least 3h, since the outer spans each cover two
issues after the first. With per-date errors bounded by e at
33 and f at 35, the lower bound becomes 3h − 2(e+f). No value
of h in physical units is assumed.

There is a prediction in the other direction. Keep the flights
stable and use the [new timing rule](COMMON.md) only at 33.
The 31-receipt interval at 35 from 96 to 127 must then be
**shorter** than that from 127 to 158 by g₀ + 2g₁ + g₂.
The full three-reader witnesses provide examples in which this
is possible. No deduction here identifies the variation with
gravity or locates it uniquely in either the clocks or the flights.

## Which extra record could carry the difference?

Both intervals at 35 include twelve issues through each door
and twelve receipts through the first slot. The second and third
slots contribute (10,9), then (11,8). At 33 these counts occur
in the opposite order. If each code has a separate additive
duration w at each reader and flights are stable, subtraction
requires

    (w₄ − w₅) at 35 + (w₄ − w₅) at 33 = g₀ + 2g₁ + g₂.

This is a necessary constraint on a more detailed calibration.
A price depending only on the total number of arrivals loses
precisely the distinction tested here. The identity alone does
not establish per-code prices. Run `python3 -IBS reversal.py`.

[Keeping 52's count at both receivers](PAYER.md) restores a
four-reader comparison on the tested windows.
