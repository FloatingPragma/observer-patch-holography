# Which records enter the joined estimates?

The [joined guide](JOINED.md) uses three distinct preparations.
A local transfer tests inertia. Spatially split transfers test the
two contact spectra. Local filters select a rest preparation for
the work measurement. Each estimate reports its own conditioning.
The counts are simulated samples from the finite instrument laws.

## A local launch and two separate kinetic readings

Make one whole transfer at the middle homes. On one half this
adds a column initially at home to the occupied product. On the
other it removes one. Evolving all columns by the same unitary
leaves the difference of occupied projectors equal to the
propagated added projector, or its negative for a removal.
Thus the difference of loaded and blank occupation at the left
is a single-charge signal even when the background moves. Use
blank minus loaded occupation on the right. The
[direct calculation](local_recoil.py) measures the filtered
occupied orbital on A and the corresponding vacancy on B,
including the double and empty outcomes.

Each detector uses the [72-step local delay](../open_guide/READINGS.md)
with effect vv†. On the right use the conjugate column with
the tip sign reversed. At either common field 0 or −1 the
upper-line projection has norm below 5 × 10⁻¹². Use the
[weak coupling](RECORDS.md) with its separate neutral calibration.
For the lower contact line, the amplitude to return to the
starting end is proportional to

    [exp(−imt) + (1−r)exp(−iEt) + r exp(iEt)]/2,
    E² = m²+k²,    r = (E−m)/(2E).

This follows by decomposing the local home into equal and opposed
inputs and exponentiating the balanced two by two block. Dropping
the small component changes a probability by at most 2r. The
excess is then its initial value times (1+cos((E−m)t))/2.
This argument uses equal mirrored costs. The [unequal controls](DISPERSION.md)
show why the hypothesis matters.

The tested tip increment is at least 3/108. At 1/108 the contact
characteristic polynomial is positive and its derivative is
negative, with its vertex above that value. Hence m exceeds
1/108. This conservative bound and k below .0007 give

    0 < E−m ≤ .0007²/(2/108),    r ≤ (.0007/(2/108))².

Use time zero and 2¹⁷ through 2²⁶ in powers of two. Intersect
all cosine branches consistent with each measured ratio and
its errors. Reject an unresolved excess or more than one
remaining interval. Invert the shift as in [the finite proof](DISPERSION.md).
Each of the 88 rates uses 16 million simulated trials. With
ε = √(log(2K/.01)/(2n)) for K rates and n copies, allow
2ε + 10⁻⁵ on differences, then the separate 2r bound on
nonzero counts. The [independent two-mode test](test_joined.py)
checks the long numerical propagations. No pair energy enters
the inverse.

## Predict a reversal from local clicks

On both halves use three rotations through neighbouring homes
to split the launch into equal amplitudes at the outer contacts.
For a rotation on 0 and 4, move the intermediate input aside,
split and undo the first rotation. The mirrored sequence uses
6 and 10. Either relative sign is available. The [local fit](closed_plan.py)
uses only equal inputs on both halves. It reads the near tip
of each leg. With d the local positive increment, define

    Ω² = 4g²+d²,    m = g+(d−Ω)/2.

The excess at one of the two equivalent tips is
2(g/Ω)² sin²(Ωt/2). At count two compare the symmetric and
antisymmetric single outcomes on that contact. The change in
their difference is 2gd sin²(Ωt/2)/Ω². This uses loaded minus
blank for both sign comparisons. On the vacancy side the hole
orientation and the deficit each reverse the sign. A resolved
positive reading selects the positive root for d.

Use the [frequency triples](../native_pairs/frequency.py) and
the isolated neutral calibration at 1, 63, 1023, 16383, 262143
and 4194303. There are 672 rates in the charged fit. Use 16
million trials each, ε plus 10⁻⁷ per rate, twice that allowance
on differences and four times it for the sign. The gain
calibration uses binomial inversion and monotone refinement
at .01 family risk, independently of the charged counts.

For the reversal use a balanced central exchange.
Both alternatives keep all electric copies. At count t undo the
outer rotations and mix the two central homes with four signs.
Measure seat 6. Write L and R for the propagated home amplitudes
on the two physical halves. Subtract opposite outcomes to recover
the real and imaginary parts of conjugate(L) times R. Indeed
the off-diagonal comparison removes the extra column and refills
the missing one. Their two overlaps multiply. The occupied
background cancels by subtraction. A permanent copy of the
central field distinguishes the two alternatives and eliminates
both differences.

The [reversal replay](reversal.py) uses the complete stock sectors
and the actual final rotations. The forecast uses the fitted contact
matrices. Each equal input contributes the corresponding uniform
amplitude and each opposed input the corresponding diagonal entry
of the moving block. For contact half-widths u on g and v on the
larger uncertainty of a or b, the operator uncertainty is at most
4u+v. The product error is at most 2t(4u+v) by unitary variation.
Add 10⁻⁷ for numerical error and 2ε for counting. All 80 complex
comparisons pass on counts 3, 11, 37, 113 and 311, both input
signs independently and four field settings.

For equal inputs the return contains four sums of the two contact
frequencies. Only the sum of the two lower lines lies below π/2.
A binomial delay of 96 choices leaves at most |cos(π/4)|⁹⁶
of each of the other three on these settings. Extract
the surviving frequency by [phase differences](../open_guide/return_clock.py).
The reversal bank uses K = 464 rates including this clock. Repeat
with a cost of 1/108 per transferred lower. All four reversal
prices move outside the forecasts although the local occupations
are unchanged. This control is a separate family.

## Work and exchange

For the [work measurement](local_work.py) use the local delay
filters after transfer and before the spatial rotations. On
the B side the remaining single starts at its tip. Its generator
above the full word is the reflected A contact at that bias.
Its amplitudes are the reversed filtered pair. Success ranges
from .24508 to .26125 per whole transfer. The first refusal on
either side remains in the preparation records. Compare each
half against the blank at counts 1 and 23 by the [local switch
probes](RECORDS.md) using 32 million trials per signed term.
The two calibration families and the 16 work intervals each
use .01 family risk. Every work interval contains its own
contact line. At each unequal setting the half-total lies
outside both arms' work intervals.

The [two-transfer test](complement.py) first moves the added
lower and hole to the far homes, freeing the central transfer
for a second pair. Compare coincidence of both middle seats
on the left and both middle vacancies on the right at count
seven. Subtract the single-input rates and restore the blank
as in the [exchange argument](../open_guide/SPIN.md). Eight
million trials per input give −.0000104 and .0002078 within
.002717 of zero. Unsigned crossings give .216759 on both halves.

A [separate fork](fork.py) supplies both charged projections
from one common B guide. If i and j transfers feed the two
positive copies, the three outward relay fields are 3i, 3j
and −3(i+j). The hole factor depends only on the occupied
input ports. Both assignments of those inputs to the two
projections leave the same normalized hole factor. In the
order positive rails then hole guide, a transfer crosses a
total number of positive stocks fixed by the number of earlier
transfers. The resulting common sign cancels from the rates.
Tracing the hole factor therefore retains the full two-rail
comparison. The replay verifies the junction payments, the
common factor and all 120 angular responses at both fields.
If a separate record distinguishes the first route, the
angular dependence vanishes. The signed frame and the exchange
operation are supplied throughout.

Risk statements refer to their own families of independent
draws. Combine families by adding their risks. Numerical
allowances are checks on this finite implementation.
