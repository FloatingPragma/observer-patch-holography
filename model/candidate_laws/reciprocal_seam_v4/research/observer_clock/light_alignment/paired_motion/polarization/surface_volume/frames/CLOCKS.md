# What frequency do the optical readers infer?

**2a · One field write per charge count fails the moving comparison.**
With a neutral calibration the spread between the two frame
estimates decreases with refinement. A separate measurement at
the same winding resolves the effect of lattice dispersion.

[Settings fixed before the calculation](STANDARDS.md) ·
[Reader](standards.py) · [Independent check](test_standards.py) ·
[Scope](README.md)

## A contact calibration from another guide

Use [Bernhard's D–L comparison](../../../../../../../openwave/row_26/contact_transfer.md)
with D = 1597177739 and L = 1597177738 in the two L-centred
preparations. Their three contacts start with D lower and L
positive. Adjust the last spectator to balance the centre.
The two first visits have electric readings 0 and −1 with
a jump of four thirds. The four measured probabilities are
the hop p and odd rate o at each visit. On the given short
branch the exchange g, half detuning d and price χ per squared
electric reading satisfy

    r = (1/2−o)/p,    g = asin(√p √(1+r²))/√(1+r²),
    d = g r,          d₀−d₋₁ = 4χ.

The last relation follows by differencing half the change
χ((e+4)²−e²)/2 at successive starting readings. The fork uses
a different jump of three and the balanced integer partition.
Its positive terminal bias is thus predicted to be 3χ if the
same coefficient and material count apply. This cross-check
uses neither the local moving probes nor an empirical mass.

Bound r first using the opposite corners for p and o. Bound
the arcsine on the resulting positive interval, divide by the
opposite endpoint of the positive denominator and intersect
the two g intervals. Interval subtraction and multiplication
give the following predictions in coarse angular units.

| Home | g | Terminal bias |
| --- | ---: | ---: |
| 1597151118 | .78539755 to .78539898 | .02777572 to .02777904 |
| 1597151106 | .78539745 to .78539898 | .02777606 to .02777939 |

Both agree with the [local detector](METER.md) and with the
direct resting cost at balance. A price offset or the shorter
trunk changes the delivery cost while keeping the terminal
prediction. Cross-calibration on this menu does not establish
a common proper time. The [prepared clock comparison](../../../../../../../openwave/row_27/shared_lapse.md)
shows why even unchanged spectral spacings can give different
ratios on a change of reference.

## How are the clock records matched?

**2b ·** Reproduce the four propagated [v4 fringe
standards](../../../../../../../openwave/row_21/fringes.md) at each
period N. The L pair has windings (2,−2) and R has (4,−1),
all transverse windings zero. The negative half-sum and the
half-difference of the two measured phase gradients give
the rows of each clock matrix B. These are calibration means
from the field calculation. The clock rows operate on field
writes and longitudinal displacement. They are independent
of the two receiving homes. L and R are two coordinate
systems that each home can use on the same recorded events.

The **supplied** spatial match is the even displacement x of
the optical experiment to the paired translation
(h,l,r) = (x,−x/2,−x/2). Its measured chart length is √3 x/2.
Use the homogeneous travelling waves of the complete interior
with n = N/128. Set ρ to the number of matched counts per field
write. Test both ρ = 1 and ρ = ω/s₂, where ω is the positive
time coefficient of the L clock and s₂ is the angular rate of
the neutral transfer at winding two. This latter choice matches
one neutral phase rate. No charged return or target mass enters
the matching. A rate is a ratio of phase slopes, without a
presumption that a particular fractional write occurred.

For each of −5, −3, 3 and 5, use the unoccupied part of the B
seat in the [occupied fork](../LIMIT.md). Compare it with the
parked arm at one and 46n counts. A trial gives a quadrature
of Z exp(−i t e) including all unsuccessful transfers.
The short record selects the winding of the later one. At
the long stop compare the complex detector return again at
two longitudinal positions separated by N/16. Their phase
difference divided by the separation gives k. The reader
needs the stated single-turn spatial branch, |k| N/16 < π.
It receives no wavelength or winding index in this inversion.

If a measured complex number z has component error ε, its
angle error is bounded by asin(√2 ε/|z|) when the disk excludes
zero. Add the angle errors for the position difference. The
short record must select exactly one time winding under these
errors. Keep the known-setting calculation for comparison.
The separate count reader also measures the neutral pilot and
the neutral transfer on a copy of the tested wave. Start on B,
remove both electric costs, and count transfers to A after
24n counts. At transfer frequency s the probability is
sin²(24n s). The tested branch satisfies 0 < 24n s < π/2.
This follows from the [uniform bound](../LIMIT.md) with
longitudinal wave number 4π|u|/(√3 N) and |u| ≤ 5.
Invert each probability interval on that branch.

On team B's coordinates the two components of the phase
covector, in common coarse angular units, are

    (−n ω e, n (ω/ρ) k) B⁻¹.

The common factor n ω/ρ converts optical units to coarse
charge intervals. The squared candidate rest frequency is
the first component squared less the second squared.
For ρ = ω/s₂ the spatial prefactor becomes n s₂ directly.
Propagate absolute errors through the product and absolute
inverse matrix. A component a with allowance d contributes
at most (2|a|+d)d to the squared error.

## Which records agree?

With ρ = 1 all 64 squared estimates across the two homes,
two optical frames, four periods and four waves are negative,
between −.010874 and −.003413. The corresponding maximal
allowance is below .00000023. This excludes that clock assignment
on these probes. It is not evidence for a negative physical mass.

| Period | Neutral ρ from ideal rates | Range of positive estimates from counts | Spread |
| ---: | ---: | ---: | ---: |
| 128 | 2.771391 | .02776420 to .02785250 | .00008830 |
| 256 | 2.772039 | .02777464 to .02779671 | .00002206 |
| 512 | 2.772201 | .02777699 to .02778256 | .00000556 |
| 1024 | 2.772242 | .02777760 to .02777899 | .00000138 |

The ranges give the central square roots including the translated
detector and counted pilot. The largest allowance in the squared
quantity is 9 × 10⁻⁸, or less than .00000163 on a root here.
The coarse differences exceed counting noise. Even at period
1024 exact equality at finite pitch is not a prediction.

For an independent check let α = 2π/N. The field step
gives frequency 2 asin(√((1−cos(uα))/9)) at axial winding u.
The neutral transfer has r = 8w sin²(uα/2) and
vₓ = 2√3 w sin(uα), w = g/16, from the eight inclined
double steps. Hence ρ tends to 64/(3π√6). On this time
assignment the calibrated speed agrees in the limit, and
the relative clock rows tend to (5/4,−3/4) and (−3/4,5/4).
They preserve the difference of squares. Under the changed
electric refinement the [uniform estimate](../LIMIT.md)
now gives a common limiting reading M. Keeping the original
electric cost per count gives about .22222 at winding 5
and period 1024, growing with n.

There is also a finite alternative that uses the actual
dispersion. The local neutral transfer at the **same** winding
gives the observable difference n²(e²−s²). At balance on
the uniform array the two-rail identity makes this exactly
M² under the changed scaling. Its square-root intervals
across the 32 tests all contain 1/36 and together lie within
.02777762 to .02777794. This is a measurement on a supplied
neutral comparison channel. The optical estimates provide a
separate test of the large-scale interpretation.

## After a remote release

The [returned contacts](../../../../../../../openwave/row_27/wake_clock.md)
provide a second test with a different charge transfer. Use
[two launches](../../../../../../../openwave/row_26/balanced_signal.md)
at (0,0) and (2,0) on the radius 3000 registration below.
Each of the six source transfers leaves the sum of the two
incident face energies unchanged. This check covers those
faces only. After three field writes and return, B (1597177784)
has positive colour 2, K (1597177787) a vacancy and A (1597177764)
the other positive colour.

On separate copies [count](contact_check.py) exchanges at visits
1, 129 and 4097, and the odd outcome at the first visit, for
each of AB and BK. Use the same short branch as above, checking
that each preceding interval selects one increasing branch of
the next squared sine. AB supplies g from two equal charges.
Reject a resolved AB detuning or incompatible BK exchange. BK
gives a signed half price in two ways from the same counts,
using the contrast g r and the beat sign(r) √(ω²−g²).
The beat uses sin²(nω) = pₙ(1+r²), so the estimates are correlated.

For BK the electric jump is −1. Subtracting d(e) =
χ((e−1)²−e²)/2 at e = 0 and 2 gives 2χ. The balanced fork
then predicts 3(d₀−d₂)/2 per matched count under equal electric
and clock calibration. Neither decoder takes a fork price.

| Simulated copy | Contrast prediction | Beat prediction |
| --- | ---: | ---: |
| Observer 0 | .02777459–.02778076 | .027777650–.027777894 |
| 1597151106 | .02777491–.02778109 | .027777648–.027777892 |

Despite the resolved change of the BK beat, the AB intervals
overlap. The same electric coefficient accounts for the shift
with a fixed exchange angle. Treating every shift as a change
of elapsed time would contaminate a comparison of rest energies.
This tests the common calibration on prepared copies with
coherence through 4097 visits. The two contacts and the fork
share a prescribed electric price law.

## Source and limits

The [D–L extract](../../../../../../../openwave/row_26/contact_transfer_input.json)
pins the Level 202 preparations of release
`20261203-electric-seams-v1`, shot zero, seed 2026120202.
Manifest SHA-256 digests are
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`
at radius 3000 and
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`
at 13952. The optical field uses the regular continuation of
the six-neighbour camera with rim member 1557806997 at radius 7904,
manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The camera rim is listed in the [field receipt](../../../../../../../openwave/row_21/fringes.json).
The contact trials, propagated optical patterns and charged
trials use different preparations. Matching their length and
time standards is an explicit design comparison. There is no
measurement here of the ratio of these clocks on one underlying
v4 preparation or of a conversion to seconds.
