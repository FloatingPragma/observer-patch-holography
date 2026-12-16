# What can two addresses tell a receiver about depth?

**2a · L and R each infer .29449 to .29458 radians per 256 local
counts for one charge at rest.** Use the work paid at a single
address. A second address labels the spectral lines by interference.
Neither receiver needs a momentum selector, a value for the charge
fee or a reading at rest for the fit.

**2b · Both receivers recover period 124, shift (51, −34) and
separation 47.** Their measurements predict a split between two
higher lines with the same surface motion. An independent internal
ladder matches the calibration and misses the split. Encoding all
124 layers as coupled internal modes on a surface ties the predictions.

[Design](PLAN.md) · [Detector](emitter.py) · [Inference](reader.py) ·
[Predictions](compare.py) · [Direct checks](test_points.py) ·
[Scalar implications in Lean](Point.lean) · [Calibration at 1950](CLOCK.md)

The [Level 202 comparison](STAR.md) recovers both exchange
and electric coefficients at D without supplying either.
It checks the scale transfer on a second set of charged records.

The [two-offer comparison](PAIR.md) uses exchange on these
same lines. Both supplies select the same resting doublet
as the plane-order detector. Joint transfer probabilities
are of order 10⁻²⁰.

## Which work records?

Use the [paid sheets](../README.md) with no phase cut. Each sheet
has side S = 2048. On fresh copies L adds a lower, R removes one,
each at its own address. The bank contains all negative modes.
For a randomly chosen one of 32 seats, exchange it with a filled
or empty supply port of zero price. The neutral store loses the
bank's energy gain. A transfer changes the lower count by one.
The signed fee b per transfer moves every work line by the same
amount. The controllers, reference and common units of the two
local clocks are supplied. Work is in radians per T = 256 continuing
counts including waits from the matched release.

For each momentum the lowest band of one sign has two spin seats.
On V translated addresses each normalized plane wave contributes
1/V locally after summing the internal seats. Uniform random choice
therefore gives 2/(32V) per momentum per offer. This follows by
taking the trace of the signed doublet projector. At zero pitch
one momentum contributes. A travelling pair at opposite pitches
has twice its weight. The sum over all available bands is one half.

Use a separate bank of trials for each pair of input addresses.
Pick a fair arm sign a and superpose the two corresponding seats
with relative amplitude a, normalized by √2. Conditional on the
line, the mean recorded sign is cos(k·d) for displacement d.
For the spin-sensitive comparisons replace the second seat by
i times the corresponding spatial matrix α applied to that seat.
The conditional sign becomes

    s sin(k·d) y_axis / E,

where s is +1 for L and −1 for R, y the kinetic vector and E the
positive energy before adding the fee. Tracing α against the
projector gives this ratio. Both members of an opposite pair
give the same answer. The [full matrix calculation](test_points.py)
builds the superposed inputs in the unreduced 32-seat basis.
The two-address tests require coherent transfers on fresh copies.
A localized supply can select a spatially extended energy eigenmode.
The [null point detector](../electric/RELEASE.md) tests a different
event, namely the return of energy from a prepared plane wave.

## Resolve the lines without a normal selector

Use q = 2π/S. For surface harmonic (i,j) the allowed normal
angles in the declared family are

    p = (2πl + q(iX+jY))/D.

The two surface contrasts at displacements 64 give cos(64qi)
and cos(64qj). The comparison at (256,256) fixes the relative
sign of the small harmonics. Keep one representative under
simultaneous reversal. The reader requires a unique small
label. It retains all other counts outside the fit.

For the specified controls a debit through five implies
E < 5.121. At an angle within .064 of π the internal diagonal
d exceeds 2.99 and the least singular value of dI−2S₋ exceeds
.99 before scaling, where S₋ is the internal down shift.
Elsewhere the kinetic bound forces each angle close to zero.
Thus |i|,|j| ≤ 19. For the ordinary and slow laws the norm
of (qi,qj,.9p) is below .057, by the sine bound. Cauchy
gives 2π|l| ≤ .057 √(2 × 64²+(136/.9)²) < 4π. The internal
ladder control below bounds its pure normal step directly.
Deleting the first row and column of the internal link square
leaves a least eigenvalue above (2−d)², sufficient here to
exclude the other seven bands. The [isolation test](test_points.py)
checks every fitted and reserved group against the complete
retained spectrum of each trial law, including degeneracies.
Arbitrary spectra could put unresolved lines in one meter bin.

## Remove the fee

Let a be the energy of the first x harmonic without the fee.
Read work increments d and e from the first to the second
and third x harmonics. In the fixed-mass limit the ratio of
the corresponding differences of squared energies is a weighted
average of

    R(u) = 8u(2u−1)/(4u−1),    cos²(q) ≤ u ≤ 1.

Indeed (sin²(3t)−sin²(t))/(sin²(2t)−sin²(t)) equals R(cos²(t)).
The surface and normal contributions both have |t| ≤ q and
positive denominator where nonzero. R increases on this
interval. For that ratio r and first kinetic square K,

    a = (e²−r d²)/(2(rd−e)),
    K = d(2a+d)/(4u'−1),    cos²(q) ≤ u' ≤ 1,
    m² = a²−K,    b = W₁−a.

Here u' is the corresponding weighted mean for doubling. Bound
the variation of the internal eigenvalue at each input by
Tπ Σ kᵢ⁴/128 from the norm of the diagonal link change. Use
the period and shift limits in the design for each |kᵢ|.
Widen the work intervals before fitting. Reject unresolved
denominators or nonpositive price squares.

The [parity control](SPIN_PLAN.md) uses local inputs of definite
internal reversal parity on the first and third harmonics.
After correcting for stock sign the mean parity is rⱼ = mⱼ/Eⱼ.
Divide W₃−W₁ by 1/r₃−1/r₁, widening the numerator by the two
link bounds divided by the lower parity endpoints.

| Reading in radians per T | L | R |
| --- | ---: | ---: |
| Three harmonics | .2944919 to .2945733 | .2944920 to .2945734 |
| Two parities | .29183 to .29875 | .29137 to .29827 |
| Predicted signed debit at rest | .38448 to .38462 | .20448 to .20462 |
| Reserved signed debit | .38455008 to .38455023 | .20455009 to .20455023 |

The parity estimate shares two work readings with the first
fit. Both receivers also predict the weight of the rest line.
Reducing the internal coupling to three quarters gives a price
between .22085 and .22094.

## What selects a third response direction?

For the first x, y and (1,1) harmonics subtract the squared
rest price from the squared energy. Enclose each linearized
kinetic square using 1−t²/3 ≤ sin²(t)/t² ≤ 1. The first
two give the diagonal of a matrix G. Half the third less half
the sum of the others gives its off-diagonal. In the fitted family

    G = (Tq)² [v² I + u² w wᵀ],    w = (X,Y)/D.

Here v is the surface speed and u the normal speed. The lower
eigenvalue gives v. Widen it by the Frobenius norm of the entry
errors. The first x line frequency f gives V = 1/(8f).
Dividing by S² admits D = 124 alone on both banks. Use the
higher surface-constant line to read u from the normal kinetic
term Tu sin(2π/D). The remaining diagonal entries after
subtracting the lower eigenvalue fix |X| and |Y|. The sign of
the off-diagonal fixes their relative sign. Choose X positive.
The higher line across the sheets gives cos(2πh/D), fixing h
below half a period. These are translation counts. A proper
volume requires an independent physical calibration.

With this registration the receivers predict line positions,
fringes displaced by (512,512) across sheets and both sets of
spin comparisons. Tests include doubled y, the other diagonal,
and the two higher lines at unit x and y. With the normal
step ±2π/D, the drift q(iX+jY)/D enters the same sine. The
resulting x pair splits by .2272362 to .2272365 and the y pair
by .1514910 to .1514913. The independent ladder replaces
sin²(step+drift) by sin²(step)+sin²(drift), taking the sign
of the nonzero step, or of the drift at zero step. In the
link diagonal it combines the corresponding two contributions
a and b as a+b−ab/2. This retains both calibration branches and
collapses each mixed pair to one line. The [internal encoding](../README.md#how-much-information-must-a-plane-carry)
with the full shifted wiring retains both splits.

On the unit x, unit y and higher surface-constant lines use
one common displacement (256,256) across the two sheets for
all three spin arms. Each row has a single sine multiplier.
Subtracting the Frobenius uncertainty leaves least singular
value above .408 at each bank. This excludes a fixed linear
mapping of a two-component response into those three readings.
The independent ladder also passes this rank test. Reversing
the normal spin term passes the prices and loses the third
spin comparison on all nine settings. Changing period, shift,
separation and fee to 132, (42,−27), 36 and −.055 recovers
the changed registration. The neutral survey agrees across
both sheets. These tests establish neither a unique spatial
interpretation nor the transformation law of a physical spin.

[Sampling, costs and reproduction](CLOCK.md#counter-and-work-budget)
