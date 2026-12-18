# A passing signal and a stationary clock

**2a · Optional classical detector.** On each active Rise service the
[probe](probe.py) sends two waves through the same corner contacts.
One couples to the rolling reference. The other is a massless control.
After settlement, observers with the delivered columns can estimate the
coupled mass from the launch corner and its neighbours. They predict
the signals farther away without using those receivers in the estimate.
The comparison with the rest spin uses separate reports. Both
instruments have the same prescribed dependence on the reference.

**2b · Limit.** The detector tests transport and a common rate in the
supplied optical chart. This ideal instrument has no environmental
noise, recoil, influence on repair or effect on the measured Arc wave.
The [physical interpretation](MATTER.md) additionally needs an
independent standard for free motion or proper mass. No scalar tag,
massive particle identification, geodesic approximation or measurement
off the screen is part of this protocol.

## One launch

Use [the chart](../unison/round_screen/geometry.py) reconstructed from
the agreed triangles. The calibration is δ = √(3/2)/(3R) per active
service. Let A be the diagonal lumped area, L the weighted graph
Laplacian and K the pinned operator in optical units. The stencil is

    B = 2I − δ² K = (2 − δ²/4) I − A^(−1/2) L A^(−1/2)/9.

`Probe(surface).step(age, a)` takes consecutive active ages starting
at 1. Here a is the [integral of χ²](roll.py) on this interval divided
by δ. The coefficient of the massive wave is M = a, in angular units.
Squaring the mean is the discrete convention. The control always uses
M = 0. No future marks, expected clock shape or spin measurements
enter the update.

Use one displacement launch at corner 0. For both waves set x₋₁ = 0
and x₀ = 2²⁴ e₀. At age j take

    xⱼ = round(B xⱼ₋₁ − xⱼ₋₂ − δ² Mⱼ² xⱼ₋₁).

Every step uses the rounded reports as its next inputs. Each corner
writes three signed integers in units of 2⁻²⁴, the closing massive
position, closing control position and opening launch (zero after
the first age). Ties round to even. Binary64 storage preserves these
integers exactly. The instrument rejects overflow of the 32-bit budget.
In the notation of [the two-receiver identity](MATTER.md), x₀ plays
the role of r₁. The first two closes suffice to test the mass effect
at the source and across one edge.

For any fixed coefficient the oscillatory stability condition follows
from δ²(1/4 + M²) + 2 maxᵢ(degreeᵢ/Aᵢ)/9 < 4, with weighted degrees.
The check uses the row bound on the similar area-normalized Laplacian.
At Level 3 the bound is at most 2.666 through M = 8. A changing mass
can supply energy to the wave. This check does not establish uniform
stability for arbitrary modulation. Retain the finite overflow check.

## Decoding and held tests

Pass only the contiguous active window to `read(surface, measurements)`
or `audit(surface, measurements)`. The array has shape
`(ages, corners, 3)` in the integer codes above. Empty rows outside the
service window are excluded. The decoder checks the launch. Ages match
the original rows, with no lost endpoint.

Use the corner 0 equations and the equations for its immediate
neighbours. Only positions through the second ring are needed.
For one channel let v be xⱼ₋₁ on those equation rows and set
r = B xⱼ₋₁ − xⱼ₋₂ − xⱼ there. Each residual differs from
δ² Mⱼ² v by at most ε in code units. Thus

    estimate of Mⱼ² = (v·r)/(δ² v·v),
    absolute error ≤ ε ‖v‖₁/(δ² v·v).

The point estimate is signed, with no clipping at zero. A zero
denominator is unresolved. In exact stencil arithmetic ε = 1/2.
The code uses 0.5001 for binary64 on these short rows. With at most
seven entries, row Euclidean norm at most 2, and inputs below 2³¹,
the absolute dot-product sum is below 2√7 × 2³¹. The mass term is
below 4 × 2³¹. The extra 0.0001 bin covers the short dot products
and subtractions at these scales. This allowance concerns arithmetic
on the selected chart. It excludes physical calibration error,
uncertainty in the chart and any continuum approximation.

The audit forecasts the complete held trajectories from the registered
launch and the series of near estimates, using no measured positions
to restart propagation. All corners at graph distance three and beyond
are held. The score is the Euclidean norm of the prediction error
divided by the norm of the held signal across all these corners and
ages. Alternatives use M = 1, M = 0 and the estimated opening mass
held fixed. A separate one-step check at each held corner uses its
reported neighbours. Allow ε plus the near mass-square error times
δ² times the absolute preceding position. The massless path also
receives an independent replay from the launch. This is a spatial
test after delivery. The time profile was estimated at every age.

## Settled records

The [test of the delivered tapes](test_probe.py) verifies every
[Rise preparation](candidate.py) against the version receipts. It
requires all homes to agree on the active window and all copies of
each corner report to agree before decoding. On the [primary
history](records/rise/home.json), seed 25501, the 37 service rows reach
all 626 held corners. The inferred profile predicts their positions
to relative error 0.0000021. Holding the opening mass fixed gives
0.265. The nominal unit-mass prediction errs by 0.146.

Across the thirteen histories the largest inferred relative error was
0.0000037. Every held one-step check passed and all massless replays
were exact. Frozen opening mass also predicts the equilibrium and
frozen controls within 0.000003. Unit mass predicts the frozen history
exactly. In the 20-service outward trial only 485 of 626 held corners
registered nonzero positions. Zeros remain in the comparison.
Matching active windows and reference inputs produce identical wave
reports even when the spin bias, launch delay or allocation changes.
In particular, the quiet, vacuum and horizon controls have identical
probe reports. Their inferred relative error is 0.00000264, against
0.322 at frozen opening mass. The thirteen records therefore do not
supply thirteen independent estimates.

## Bench checks

With Level 3, initial (5/4, −3/4) and 37 completed reference services,
the standalone test reached all 626 held corners. The largest observed
mass-square error was 0.000088 against a maximum allowance of 0.000150.
The relative errors were 0.0000021 with the inferred profile, 0.146
at unit mass, 0.569 at zero and 0.265 at frozen opening mass. All held
one-step tests passed. The control replay was exact. These are
instrument checks using the specified inputs. Only this bench check
uses the known input profile to grade the mass-square estimates.

[Tests](test_probe.py) cover 20 to 46 services, a changed distant
reading, the two local transfer identities, zero coupling and invalid
launches. Run `python3 -B -m pytest -q model/candidate_laws/unison_rise/test_probe.py`
from the repository root.
