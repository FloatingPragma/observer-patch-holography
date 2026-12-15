# Which volume can the rim observers recover?

**Light and one slower family of exits label the
same radial shells.** Within the [static spherical
comparison](RIM.md) the two angular curves fix the
proper volume in rim units. The clocks and calibration
of the probe matter. A flat ball with varying probe
energy can have the same complete exit data.

[Survey](survey.py) · [Count bounds](RECOIL.md) ·
[Independent shell and trajectory checks](test_rim.py) ·
[Station clock ambiguity](../../../openwave/row_27/clock_transfer.md)

## 1 · Match the shells without an interior ruler

Use the launchers, swept angles and monotone turning
functions W of the [rim test](RIM.md). For each lower
sine a in (0,1) form

    U(a) = (1/π) ∫ₐ¹ Φ(b) db / √(b²−a²).

Substitute the two-leg angle integral and exchange
positive integrations. At fixed W ≥ a the inner integral
becomes

    ∫ₐᵂ 2b db / [√(W²−b²) √(b²−a²)] = π

by setting b² = a²+(W²−a²) sin² θ. So U(a) is
exactly the length in the inward label dU = |dℓ|/r
from the rim to W = a. No derivative of the angular
data is needed.

At the same U invert the two decreasing curves.
Call their values X(U) for light and W(U) for the
first massive setting. Use the independent work
calibration and the [angle inference](RIM.md) to
determine K = (E₀/m)²−1. Then

    (r/R)² = X² + K(X²−W²),      N = (r/R)/X,
    3V/(4πR³) = 3 ∫₀^∞ (r/R)³ dU.

The second equation for volume follows from the
shell element 4πr²|dℓ|. Thus the angular functions
determine the radial metric in these units. An
independent length scale, for example the [light
time and angle calibration](../../../openwave/row_26/timelike_volume.md),
would set R. The inversion uses spherical symmetry
and a two-dimensional round set of bearings. It
does not select that dimension from competing
descriptions of the same observer records.

## 2a · Finite survey

At each threshold a choose ξ uniformly in [0,1]
and b = a cosh(ξ acosh(1/a)). Compare the angle
to an independent uniform threshold on [0,2π].
The hit probability is U(a)/(2 acosh(1/a)). Use
both probes at a = j/512 for 64 ≤ j < 512. The
896 count pairs have seed 4077605820 and use the
same error family as the [mass reader](RIM.md).
The control with λ = .4 uses the first mass input.
Both sets of forward probabilities agree with
independent turning roots within 10⁻¹⁰.

If the lower bound on U(a) reaches u then W(u) ≥ a.
If the upper bound is at most u then W(u) ≤ a.
Take the strongest bounds at each of 2049 equally
spaced depths from zero to two. Throughout each
cell use the lower X bound at the deeper endpoint
and upper W bound at the shallower endpoint for a
lower estimate of (r/R)². Exchange the choices for
an upper estimate. Evaluate both endpoints of the
K interval in each case. Intersect with nonnegative
values, raise to the power 3/2 and sum the cell
bounds with their widths.

To bound the tail use N ≤ E₀/m, X decreasing and
∫X² dU = 2p(light). Subtract the lower sum for X²
through depth two from the upper total. Multiply
the residual by 3(E₀/m)³X(2) with upper endpoints.
This adds at most .01670 to the upper bound.

| Quantity | Rim inference | Independent control |
| --- | ---: | ---: |
| 3V/(4πR³) | 1.19572 to 1.26283 | 1.222815 |
| N at U = (log 2)/2 | 1.09668 to 1.10490 | 1.1 |

The independent calculation integrates 3x²N(x)³ on
the flat optical radius x from zero to one. The
clock check uses x = exp(−U). The inference never
uses this relation. These intervals include count
and discretization errors under the declared
instrument, with exact work steps and profiles
stable across trials.

## 1 · Why the calibration of the tracer matters

Write the static metric as N²(−dt²+g_opt). With
momentum covector p, the positive energy in rim units
is

    H = √(g_opt⁻¹(p,p) + m²N²).

Take the same optical metric, set the lapse to one
and give the tracer a position-dependent rest energy
m N instead. At the rim N = 1 so the preparations
and the work steps agree. The two Hamiltonians are
identical for every position and momentum. Both the
swept angles and the rim travel times therefore agree
for every launch, including light. In the control
above this alternative has normalized volume one.
The [trajectory test](test_rim.py) directly integrates
the variable-energy motion in the flat ball.

A separate stationary clock at the matched depth
would read a ratio of one in the flat alternative,
against 1.1 in the fixed-mass comparison. This
requires a clock independent of the probe's internal
energy and a verified identification of the station.
Without an independent test of those premises, the
two interpretations of the rim data remain tied.
