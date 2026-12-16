# What does a neutral probe predict about a turn of the charge?

**A neutral calibration predicts the sign after three
120-degree rotations and the return after six.** With
uncompensated drive directions the latter test leaves
about .029 of the trials at the difference port.

[Plan](ROTATION_PLAN.md) · [Calculation](rotation.py) ·
[Tests](test_rotation.py) · [Observer addresses and inputs](README.md)

## 2a · Set the apparatus before loading the charge

Use the [neutral calibration release](../MOTION.md) with
both prices zero. Its spatial couplings Q are shared by
design. A position actuator applies the same phase profile
to the neutral probe that the voltage applies to the charge.
Use the [two-gradient pulse L](SPATIAL.md) on the three axes.
Measure the three strengths and the strengths of the three
half sums by the two-stage count comparison. Stop calibrating.

Let G be the measured neutral Gram matrix, K its positive
inverse square root. To request a unit bearing u use a
single spatial profile along Ku/‖Ku‖. Predict transfer
strength 1/‖Ku‖. Set the [echo attenuator](READOUT.md)
using that prediction. The uncorrected comparison uses the
voltage along u itself and neutral strength ‖K⁻¹u‖.
No charged response sets either apparatus. The receipt
uses a prior price ceiling .028 to bound error only.

## 2b · From field directions to rotations

Call the ideal isometric response J, constructed below.
Write Vᵤ = J(u). Its quaternion form and unit strength give
Vᵤ†Vᵥ + Vᵥ†Vᵤ = 2(u·v)I. A transfer on b and return on a
therefore act as Vₐ†Vᵦ. If a and c are perpendicular with
a×c = n, set b = a cos(θ/2)+c sin(θ/2). Then

    Vₐ†Vᵦ = I cos(θ/2) + R(n) sin(θ/2),
    R(n) = Vₐ†V𝒸,      R(n)² = −I.

The alternating part of Vₐ†Vᵦ is bilinear and depends
only on a×b. In a right-handed orthonormal frame take
R₁ = V₂†V₃ and cyclically. Then R₁R₂ = −R₃ and reversing
the order changes the sign. This fixes the composition
convention for the ordered comparisons. A full turn gives
−I and two full turns give I regardless of the initial
transverse direction. The real trace overlap divided by
two between pairs (a,b) and (d,e) equals

    (a·b)(d·e) + (a×b)·(d×e).

A difference port reads half of one minus this overlap.
Use the preselected [directions](ROTATION_PLAN.md).
Each X below denotes one 120-degree command. The alternative
starting direction uses the same plane. The last row
compares 180-degree commands about two axes of dot product
−32/49. The uncorrected prediction uses normalized K⁻¹u
in place of each commanded direction.

| Difference port | Predicted | Observer 0 | Home 1597151106 | Error bound | Uncorrected at observer 0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| X against idle | .25 | .249999 | .250002 | .00197 | .225690 |
| X² against idle | .75 | .750001 | .750002 | .00392 | .699012 |
| X³ against idle | 1 | 1 | 1.000000 | .00588 | .992677 |
| X⁶ against idle | 0 | 0 | <10⁻⁹ | .01176 | .029076 |
| Changed start | 0 | 0 | <10⁻⁹ | .00392 | .003174 |
| Two axes | .826531 | .826532 | .826528 | .00392 | .785651 |

Both uncorrected runs also match their neutral predictions.
The six-turn difference excludes using the chart bearings
directly at the stated precision. Calibration specifies
how these observers turn a charge by changing scalar
voltage profiles on the finite array. It leaves open
whether ordinary rotated matter realizes the same
transformation without these controls.

## Uniform bound over all commanded directions

Use the real norm of matrices from [the current calculation](SPATIAL.md).
It equals operator norm on every real mixture. Let A have
the three exact neutral L columns. Then (AK)ᵀ(AK) differs
from identity by at most η = ‖K‖² times the norm of the
entrywise Gram error bound. Polar decomposition gives an
isometry J within η/(1+√(1−η)) of AK.

Let Dₘ(v) denote the derivative at zero gradient of the
one-count transfer with price m. In the B to A block the
propagator is −i Q† sinc(√(QQ†+m²)), with sinc x = sin x/x.
It kills the constant B input. Differentiating the phase
therefore leaves only the input position factor. Since
sinc √x = ∫₀¹ cos(s√x) ds, the magnitude of its x derivative
is at most 1/6 on the positive line. Pass Q† through the
spectral function. On the constant input Q†X equals the
commutator with position and has norm at most b₁ from
the [spatial bound](SPATIAL.md). Hence

    ‖Dₘ(v)−D₀(v)‖ ≤ b₁ m² / 6.

Put E = 9.55 × 10⁻⁷ plus the numerical amplitude allowance.
Each L differs from (t/3)D by at most E. The neutral matrix
uses three such columns. For every unit u, multiplying the
charged response at Ku/‖Ku‖ by ‖Ku‖ gives a vector within

    δ = η/(1+√(1−η)) + ‖K‖ [(1+√3)E + t b₁ m²/18]

of J(u). Both homes give δ below .000911. The relative
strength error is at most δ. For the normalized direction
the angle from J(u) is at most arcsin δ by the tangent
to a ball of radius δ around a unit vector. Use the chord
length in the operator error. The same proof applies to
raw drives after changing the command to normalized K⁻¹u.

Pass both strength endpoints through the 513-count
amplifier. The missed amplitude is below .00143 before
the cubic correction. Add the [occupied interchange bound](READOUT.md)
and the error of dropping the missed ports. The replay
keeps the residual phase. Add the per-exchange errors
over the two paths and then the sampling radius. The
table rounds these bounds outwards. For two homes,
twelve neutral rates and twelve charged rates per home
give combined risk at most .0048 at .0001 per rate.
The earlier price ceiling holds by construction.
The replay uses stream 4 and the same home seeds and
number of copies as the [turn test](README.md).
Run `python -B -W error -m "$m.rotation"` from that setup.
