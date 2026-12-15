# Weighing a free probe from the rim

**One light comparison and three launches at equal work
increments suffice to recover a test mass and its initial
energy when the second angular moment responds.**
Only the differences between the three work settings
need calibration. The interior clock profile drops
out. This is a finite inference within a shared
static spherical geometry. The [full angular survey](VOLUME.md)
also recovers the interior profile within that class.

[Design](RIM_PLAN.md) · [Count experiment](rim.py) ·
[Independent checks](test_rim.py) · [Spherical crossings](../../../openwave/row_26/timelike_volume.md)

## 2a · What the rim observers record

A launches at inward sine b with density 2b and a
uniform independent threshold in [0,2π]. A and
the receiver at first exit agree on the swept angle
Φ and record whether it exceeds the threshold. They
keep misses and failures. Require complete returning
chords with 0 ≤ Φ ≤ 2π on this instrument. Larger
windings would require a separately calibrated range.
Use fresh copies for light and for a fixed free
tracer at three settings. A supplies measured work
increments h between consecutive settings. No speed,
rest price, absolute energy zero or interior clock
reading enters the count reader.

Assume that the work goes into the same probe's total
rim energy, with no change to the region or the probe.
This requires an independent account of all fields,
supports and switches. The [source](WORK.md) and
[recoil](RECOIL.md) do not establish that condition
on a ball.

## 1 · Eliminate the interior

Use the [crossing assumptions](../../../openwave/row_26/timelike_volume.md#2b--from-paths-to-the-bound).
Set c = 1. Take a regular static spherical ball with
area radius r, rim radius R, proper radial element dℓ
and positive lapse N normalized at the rim. Use the
common inward radial label U obtained by integrating
dℓ/r from the rim. The optical radius in rim units
is X = r/(RN). For a free geodesic tracer of fixed
rest energy m and total rim energy E, write

    W² = X² (E²−m²N²)/(E²−m²).

For light W = X. Each W must decrease from one to
zero with increasing U and have regular simple turns.
Energy and angular momentum are conserved. The local
momentum has magnitude √(E²/N²−m²) so its angle to
the radial direction has sine b/W. Integrating both
legs gives the positive swept angle

    Φ(b) = 2 ∫_{W≥b} b dU / √(W²−b²).

Average with **2b for the angle**. Interchanging
positive integrals and substituting b = W sin θ
uses ∫₀ᵂ b² db/√(W²−b²) = πW²/4. The threshold
hit probability is consequently

    p = ∫₀¹ 2b Φ(b) db / (2π) = ½ ∫ W² dU,
    p(E) − p(light) = C/(E²−m²),
    C = (m²/2) ∫ X²(1−N²) dU.

Neither the sign nor the magnitude of C is assumed.
If C vanishes, these comparisons cannot weigh the
probe. This includes a constant lapse and possible
cancellation within the region.

Put Eⱼ = E₀+jh. With resolved nonzero contrasts
write tⱼ = 1/[p(Eⱼ)−p(light)]. Then

    tⱼ = A+Bj+Dj²,          A = t₀,
    B = (−3t₀+4t₁−t₂)/2,    D = (t₀−2t₁+t₂)/2,
    E₀ = hB/(2D),           m² = E₀²−h²A/D.

Indeed D = h²/C and B = 2E₀h/C. This fixes the
positive branch uniquely for h > 0 and E₀ > m > 0.
A fourth setting must give t₃ = t₀−3t₁+3t₂.
The reader bounds each contrast, reciprocal, linear
combination and ratio by interval endpoints. It
requires a common sign, a resolved denominator and
a positive massive branch. Rescaling h rescales both
energies exactly. An absolute laboratory calibration
would have to enter through the work standard.

## 2a · Can a reader recover a hidden input?

These **synthetic geometry controls** take flat
optical radius x in [0,1] and N = 1+λx²(1−x²). The
first mass input is the calculated [guide](../guide.py)
price at depth eight times T. The second is an
artificial comparison. The simulator supplies
geodesic motion and the masses. The reader receives
only four count pairs and h = .15. The initial
energy is .45 in both controls.

| Mass input | λ | Recovered mass | Predicted fourth rate | Measured fourth rate |
| ---: | ---: | ---: | ---: | ---: |
| .29455016 | .4 | .29378 to .29530 | .2458408 to .2458420 | .2458412 to .2458416 |
| .29455016 | .2 | .29303 to .29613 | .2479601 to .2479613 | .2479605 to .2479609 |
| .25 | .4 | .24851 to .25150 | .2471008 to .2471021 | .2471013 to .2471016 |
| .25 | .2 | .24697 to .25304 | .2485780 to .2485792 | .2485784 to .2485788 |

Each interval for E₀ contains .45. All four missed
final increments fail. At λ = 0 both mass readings
are unresolved. The [count budget](RECOIL.md) uses
2⁵⁰ synthetic attempts per marginal with seed
4077605819. The shared light error enters every
difference. The simultaneous intervals require no
independence between those differences.

For the forward calculation put q = m²/E² ≤ 1/2.
Solve W(x) = b/cos θ by bisection. The angle is twice
the integral from 0 to arccos b of the reciprocal of

    d log W/d log x = 1−q N x N′/(1−q N²).

Here N ≤ 1.1 and xN′ ≤ .1, so the derivative exceeds
.85 and the full angle stays below 2π. Direct
integration of the launch angles agrees within
10⁻¹⁰ in probability with the independent shell
integral 1/4−q(λ/12+λ²/120)/(1−q). The checks also
compare individual exits with the [independent chord
solver](../../../openwave/row_26/timelike_volume.py).

The result provides a work and bearing test for a
massive tracer. The [v4 probe](../../../openwave/row_26/timelike_probe.md)
fails a geodesic speed comparison on its specified
guide. The [dispersive alternative](../../../openwave/row_26/timelike_band.md)
has its own momentum and frequency premises. Neither
is licensed to use the formula above by a successful
recovery of injected masses.
