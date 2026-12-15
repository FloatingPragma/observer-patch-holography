# Can the middle counter tell the far receiver when to look?

**At zero field the counter picks 308.** The far receiver measures
.993465 more lowers per accepted trial than on blank trials. The
vacancy receiver on the opposite half measures a deficit of .993454.
Both separately recover the price inferred from the middle clock.

| Field | Count | Excess left | Deficit right | Work per excess left | Work per deficit right |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 308 | .993465 | .993454 | .039955 to .041216 | .039941 to .041202 |
| −1 | 232 | .994704 | .994749 | .013171 to .014388 | .013197 to .014415 |
| +1 | 237 | .983080 | .983068 | .065767 to .067084 | .065716 to .067033 |

Allow .000746 on the rounded occupation differences. Work intervals
round outwards in phase units. These are differences of means on
separate trials. The records give no individual path through the
filled background.

## How to schedule the reading

* **1 · Substrate.** Make one whole [central transfer](JOINED.md).
  Keep the central bridge closed during release. On each half use
  the [72 delay comparisons](../native_pairs/visit.py) at the near
  contact, retaining first refusals. Omit the outer rotations.
  For the paid control attach supplies to all tips and prepare the
  equal lower mode directly. Release each half at full bridge gain.
* **2a · Observer measurements.** Each middle observer reads just
  its home seat against a blank at the [clock counts](../native_pairs/frequency.py).
  Count from release on its calibrated counter. Fit separately with
  and without tip supplies. Each far observer measures both seats
  and, on fresh copies, the local switch costs. Measure the near,
  middle and connecting terms on further copies.
* **2b · Shared records.** Match preparation flags, field, trial
  choice, start and stop records. Ask for the first integer count
  from 1 through 1,024 whose lower forecast reaches .99, or the
  count with the highest lower bound if none does. At field +1
  even the largest upper bound is below .983084. This exclusion
  uses the finite model across the window. The receivers sample
  count one and the scheduled count.

The [forecast](arrival.py) fixes the choices before the [end and
work replay](catch.py). The design uses the analytic response of
this guide. The held-out quantities are the simulated detector
banks. Neither the opposite observer's estimate nor a measured
pair price enters the schedule.

## One excess column gives both predictions

The [complement calculation](JOINED.md) maps the right deficit to
the same problem as the left excess. With the signed exchanges the
occupied columns common to the loaded and blank trials cancel in
every one-body comparison. Let ℓ be the lower contact mode of
[the matched block](DISPERSION.md), m its price, g the gain and
k = √2 g. In mirrored tip coordinates the near input has equal
parts in the uniform and opposed outer combinations. The former
has amplitude u. The latter couples to the middle via the block
with diagonal m, −m and off-diagonal k. Its square is E²I. Thus

    E² = m²+k²
    u = exp(−imt),   v = cos(Et) − i(m/E) sin(Et)
    near = |u+v|²/4,   far = |u−v|²/4,   middle = (k/E)² sin²(Et)/2.

The middle home difference has magnitude |ℓ_home|² times middle.
Fit the negative of that magnitude using frequency triples on
0 < E < π/2. With paid tips m vanishes, so the control measures k.
A neutral calibration checks k separately. With unpaid tips the
positive increment (9+6f)/108 selects the positive square root
of E²−k². Occupations alone leave the sign ambiguous. At field
zero the left and right intervals lie within .040562170 to
.040562230. The filter residual in amplitude is below 10⁻⁹ on
these settings, checked by projection on the upper contact mode.

In these coordinates the three contact work differences are
m times near, −m times middle and m times far. Total work is m
since the launch occupies only the near contact and free release
conserves the generator. Hence the bridges together contribute
2m times middle. [Lean](Reading.lean) checks the scalar normalization
and balance. At count one the left bridge reading at zero field
is .031061 to .033440. The middle contribution is negative on
both sides at all three fields. At the scheduled stop divide the
far work interval by the positive far occupation difference with
its uncertainty. All six ratios contain the corresponding line.

## Uncertainty and failure tests

Use 16 million simulated trials per clock rate. For the 936 rates
allow twice √(log(2·936/.01)/(2·16,000,000)) plus .00001 per
difference. With half-widths a and b on m and k, unitary variation
bounds the amplitude error by t(a+b). Allow D = 2t(a+b)+10⁻⁷
on each population and 2(a+mD) on each work prediction using
the central m. The additive margins cover numerical and filtering
errors in this replay. The clock stability over these waits and
the matched gains are supplied.

Use n = 64 million independent draws per terminal setting and
preparation. For 36 differences of counts in {0,1,2} allow
2√(log(72/.01)/n)+10⁻⁸. For 48 signed work sums allow
√(log(96/.01) Σsᵢ²/n)+10⁻⁸. Each sᵢ is the absolute coefficient
for a binary meter and twice that for a signed bridge. Evaluate
the endpoints at all corners of the independent [neutral and
colour calibrations](../open_guide/balance.py). Each count or
calibration family has risk .01. Add risks across families.
All twelve comparisons pass for the independently propagated
stock words and the sampled intervals.

Keep the launch fixed and change the release. At field zero,
count 308, paying only B tips gives .925040 on the left. Omitting
the occupied crossing signs gives −.123098. Both miss the
forecast. A common shift of the energy of the fixed inventory
remains invisible. The apparatus determines these costs. An
electron identification and a laboratory scale remain open.
