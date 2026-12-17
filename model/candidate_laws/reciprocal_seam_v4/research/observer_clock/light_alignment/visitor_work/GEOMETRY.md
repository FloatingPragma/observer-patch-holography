# Which part of the price travels with the charge?

[Preparation](README.md) · [Home comparison](geometry.py) ·
[Interval proof](certificate.py) · [Empty guide](test_visitor_work.py)

Moving the attachment on the same six holders lowers
the cost of the negative charge and raises that of the
colour. **One common change of clock units cannot carry
both active prices between these guides.** In particular,
their ratio moves from about 7.28 to 6.02. This limits
the interpretation of the measured work as a rest scale.
The attachment labels specify the apparatus. A change
of return rate does not establish a change of physical
distance, as the [fixed-distance control](../../../../openwave/row_26/colour_range.md)
also illustrates.

## What X can distinguish

Use the [same registration and manifest](README.md) for
entries 1235, 1544 and 21352. At each entry open one
spoke from X to holder 2, 3, 4 or 5. The [replay](experiment.py)
gives the holder addresses, service order and
[balanced exterior](../../../../openwave/row_27/visitor_balance.md)
for each release. The active links start at zero.
Subtract the recorded exterior cost on each copy.
For 1235 the exterior is 14/108 in all four cases.

X uses a uniform coherent neutral sum on the six holders.
On fresh copies count how often the lower is home at nine
continuing writes. Keep the matching row of the table
if the frequency lies within the sampling and calibration
bound (about .005928) of its prediction.
The second reading uses colour on separate copies at
eighteen writes. The two right columns give the minimum
[stationary mean active work](STATIONARY.md) in radians
per continuing write, each within .000001.

| Attachment | Lower at 9 | Colour at 18 | Lower work | Colour work |
| --- | ---: | ---: | ---: | ---: |
| 2 or 5 | .102516 | .190860 | .127542 | .021172 |
| 3 or 4 | .159069 | .008508 | .141068 | .019366 |

These stops were chosen after inspecting the returns.
The [reader](geometry.py) uses the full calibration
from 1235. It receives only the first frequency when
choosing the second prediction. The interval calculation
bounds each of the four calibration errors by 10⁻⁸.
For each reading simulate 131072 independent trials
seeded by 2026120202, the address of X, stock and stop.
Add the two-sided Hoeffding radius at risk .0002.
All twelve comparisons select the correct class and
predict the fresh colour frequency within that bound.
The union risk is at most .0048. Every opposite-class
forecast misses by over .17. The mirror attachments
remain tied. The work inference uses the certified
stationary spectrum on the selected guide. These two
short launches alone need not be stationary.

## Why the service orders agree

An edge e carries a diagonal electric price Eₑ and an
exchange term Aₑ. Swapping on another edge leaves its
flux unchanged. Hence Eₑ commutes with every other
edge's terms. Write Dₑ = exp(−itEₑ) and
Gₑ = exp(−it(Eₑ+Aₑ)). The auxiliary real multiplier t
scales all three generators for differentiation at 1.
It does not set an observer clock.

1. In a period each edge has two idle factors Dₑ and
   one service Gₑ. Collect its idle factors on either
   side of its service. Moving one from one side to
   the other conjugates the product by Dₑ or its inverse.
   Thus the period is diagonally conjugate to a product
   of six symmetric factors Dₑ Gₑ Dₑ, one per edge.
2. Disjoint factors commute. Cyclic shifts preserve
   the spectrum. Reversal transposes the product and
   preserves the spectrum too. After reflection of the
   line, [enumeration](geometry.py) reaches all 720 edge
   orders from a single order for each attachment class.
   This argument uses a three-write period and one
   service per edge.
3. For U(t)v(t) = exp(−iθ(t))v(t) on a normalized simple
   ray, differentiation gives θ′(1) = i v†U†U′v at 1.
   Expanding the derivative of the three writes gives
   exactly three times the mean active work. The
   identical spectra for t near 1 therefore transport
   all stationary prices. Simplicity and the least
   prices are checked on all 140 columns of each of
   the four representative cases at 1235. The phase
   centres are separated by more than .00006. The
   [residual bound](STATIONARY.md) applies with
   5 × 9/108 + π < 4 on both representatives.
4. The launch vector is real and fixed by every Dₑ
   and every factor away from the spoke. To rotate the
   product, move the segment avoiding the spoke around
   the cut. Its conjugation fixes the launch. Transpose
   preserves the return amplitude on this real vector.
   At each position the uniform neutral sum maps into
   the span of the seven such sums, since each swap
   permutes the spectator slots. At X only the launch
   vector in that span contributes. Squaring the return
   amplitude thus gives the entire home probability
   at every period end.

## How much neutral structure is necessary?

On the seven uniform sums every generator acts exactly
as on a guide with one visitor and six vacancies. Each
flux is fixed by the visitor position. A neutral swap
fixes the sum and moving the visitor carries the sum
to the new position. The [direct generator test](test_visitor_work.py)
checks this embedding on every layer. The least rays
lie in its range by the interval projection test.
An empty guide consequently gives the same least
active work, home returns and exchange contributions
for these preparations. A neutral occupation reading
would distinguish the releases. This equivalence
does not extend to arbitrary neutral launches.
