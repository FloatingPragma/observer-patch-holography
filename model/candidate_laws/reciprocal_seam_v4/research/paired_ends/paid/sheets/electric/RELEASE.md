# What does one moving charge pay back?

**L and R recover the rest energy from two positive returns
each.** L launches one extra lower. On separate copies R
launches a vacancy. The first detector on each sheet collects
two pitches. A square on the other sheet also resolves the
maximum return. Collection at a single address fails at the
same exposure.

[Design](RELEASE_PLAN.md) · [Detector](returns.py) ·
[Reader](recoil.py) · [Full projector checks](test_returns.py) ·
[Contact and sampling bounds](README.md)

## A measurement with one sign

Retain the guide, clocks, work gate and positive spin selection.
Use equal coherent amplitudes at zero surface pitch and one
moving pitch. Collect at the first internal seat. Use the high
visitor with splitting 1/2. For each flip, record minus the sum of
store loss and splitting. Positive readings measure energy
returned by the target. Round to multiples of 1/32768. Retain
nonreturns and idle visits. Generate 2⁴⁰ accepted trials per
setting and count failed bookings back through the ordered offers.
Three independent threshold banks on [−2,512] check mean target,
visitor and store balance.

At a given pitch let h be a signed internal eigenvalue,
y the three kinetic terms, E² = h² + |y|², and b the squared
first-seat weight of the internal eigenvector divided by the
normal period. Projection onto energy sE for s = ±1 gives seat
weight b(1+s y₃/E)/2. The normalized accepted spin has weight

    b (E+h+s y₃)² / [4 E(E+h)].

For the other spin replace the numerator after b by y₁²+y₂².
These expressions follow by applying (1+sH/E)/2 to the matching
parity and dividing by its acceptance fraction (1+h/E)/2.
Multiply by the surface collection weight. The [projector
test](test_returns.py) constructs every full matrix on selected
pitches and checks spin overlaps, accepted work and refusal costs.

For one extra lower, only motion into a cheaper empty positive
level can release energy. For a vacancy, an occupied negative
level fills it. On these two pitches the only cheaper magnitude
is the rest doublet. The collecting seat couples to one member
there. Occupying that member with the matching stock removes
the return. Changing its spin restores the line. The filled
reference shows zero returns with a frequency upper bound
1.5 × 10⁻¹¹. The calculation enumerates all energy decreases.
No fee appears in a transition at fixed stock.

## What information fixes the price?

Write q = π/1024 and D₁, D₂ for the returns at q and 2q along x.
A recorded bin constrains the line to its centre ± half a bin
plus 10⁻⁵. Intersect the bounds of adjacent populated bins.
With the internal term fixed at rest m, the squared kinetic
term is D(D+2m). The normal pitch doubles with the surface
pitch. Every component has |p| ≤ q at the first launch.
Since sin²(2p) = 4 cos²(p) sin²(p), the ratio r of kinetic
terms is a weighted average in [4 cos²(q),4], including for
different normal and surface speeds. Solve

    m = (D₂² − r D₁²) / [2(r D₁ − D₂)].

The internal term changes with pitch. Its operator norm change
is bounded by Tπ(k⁴+p⁴)/128 for axial surface pitch k and
normal pitch p, from 1−cos(k) ≤ k²/2. On the declared pitches
|k| ≤ 2q and |p| ≤ 2q × 64/116 the bound is below 2 × 10⁻⁸.
Widen each return by this much before inversion. Reject
unordered lines or a denominator interval touching zero.
[Lean](Visitor.lean) checks the scalar elimination.

| Radians per T, outward rounded | Inferred or predicted | Independent comparison |
| --- | ---: | ---: |
| Rest energy from x, both banks | .29432 to .29487 | y gives .29420 to .29478 |
| Opposite stocks at rest | .58865 to .58973 | .58908 to .58911 |
| Opposite stock at rest with moving stock at 2q | .96292 to .96405 | .96338 to .96341 |
| Rest energy at three quarters coupling | .22087 to .22111 | pair gives .44180 to .44183 for twice the price |

The opposite stocks have a return of 2m at rest. With motion
the largest is 2m+D₂. The fit uses neither test. Both signs
pass even at the weaker coupling where the positive-work
window at R fails. Changing the fee to −.055 leaves the
returns invariant. Open the independent [colour survey](../README.md)
only after fitting. With inferred shifts i,j and period d, the
two kinetic terms divided by T² have a common surface part
v² sin²(q) and normal parts u² sin²(qi/d), u² sin²(qj/d).
Their difference resolves u². Reducing the normal speed by
a tenth gives .3150 to .3211 for u and .3532 to .3540 for v.
The common-speed interpretation fails on this control.

## How local can the detector be?

[Square design](PATCH_PLAN.md) · [Calculation](patch.py) ·
[Position-space check](test_patch.py)

Keep the plane-wave preparation. Centre the visiting seat on
the opposite sheet. A coherent square of width w on a sheet
of side S = 2048 gives surface weights, one factor per axis,

    (w/S) [sinc(wi/S) / sinc(i/S)]²,    sinc(x) = sin(πx)/(πx).

Translation changes only phases. Keep every lower destination.
The four launch magnitudes are below .72. For an index at
least three steps from both zero and π the surface term alone
exceeds .83. Within two steps of π the internal diagonal
exceeds 2.99, giving a least singular value above .99 before
scaling. Two indices of magnitude two give a kinetic magnitude
above .78. This leaves i²+j² ≤ 5. On each such pitch only the
lowest normal branch can enter. The other normal harmonics are
at least (2π−170q)/124 from zero modulo 2π. Those close to π
have the same internal exclusion. The work gate checks every
internal and normal magnitude at each retained pitch.

Rest gives the largest return. The nearest nonzero surface
pitch costs at least √(m²+(Tv sin q)²) up to the link bound,
leaving a gap above .109. Other returns can survive blocking.
At width 128, the least expected count of the largest line
among L and R, both axes and both pitches, exceeds 56.
The chance of missing it is below exp(−56) per setting.
Both banks recover the displayed x and y intervals and
suppress the maximum for matching occupation. At width one
the expected count of **all** resolved returns is below
10⁻⁵ per setting. The same number bounds the probability of
any hit. The reader reports no resolved maximum.

For these squares the store reserve is 1024. Let A be the
second energy moment at the seat and H the bound
T √(3v²+(9π/16)²) on the magnitude. Spectral symmetry gives
the conditional mean work 2⟨|E|⟩ in the reference. Each changed
occupation of weight u at magnitude E subtracts 4uE.
Bound ⟨|E|⟩ between A/H and √A. Compute A from the first row
of the squared generator. The uniform normal average is exact
on trigonometric degree four. Acting on the square in position
space checks it independently. Including all high energy
outcomes gives a mean between 55 and 232 per flip at width
128, and between 179 and 415 at width one. The square reader
uses a bound on this cost, with no sampled threshold banks.

The experiment supplies the periodic volume, filled reference,
fermionic exchange, coherent launch and matched clocks. A
surface model with additional internal labels could reproduce
these boundary spectra. The experiment selects neither a unique
dimension nor a physical time unit. See the [clock and scale
exclusion](../../../SCALE.md) for the single Planck tick assignment.
