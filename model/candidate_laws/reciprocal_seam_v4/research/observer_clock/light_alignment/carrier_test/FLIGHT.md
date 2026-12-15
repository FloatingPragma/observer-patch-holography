# What did the phase and the mark cost?

Use the [continuous charged generator](../joint_price/SPECTRUM.md)
on the two positions and 1677 oscillators of each contact.
The material exchange costs g(I−X), with g = π/4. In the
transported label frame X interchanges the positions.
The unitary change of frame acts by I at the root and
by a fixed unitary R at the tip. It leaves all occupation,
field and price projections equivalent, including both
positions of a coherent release. Thus every position
calculation below applies to either component and to a
label entangled with the reference.

[Design](PLAN.md) · [Propagation](flight.py) · [Checks](test_carrier.py)

## Work in radians per matched count

Use a [positive work register](../joint_price/SUPPLY.md)
to activate the first line. Multiplicity two uses the same
switch on each label. The prepared component can be fixed.
The mark removes the off-diagonal term in the charge
preparation averaged over both readings. At the root the
label and a fresh reference can then be rotated into the
Bell pair at zero change of the mean generator because
the marked branch has zero exchange expectation. The
π intervention reverses the exchange sign without changing
the other terms. Measure X on fresh copies before each
operation. The respective work means are g⟨X⟩ and 2g⟨X⟩.
For the phase use zero on an initial miss and condition on
the π choice. These are signed mean changes per activated
contact. No individual trajectory work is inferred.

| Root | Activation | Mark both outcomes | Phase on hits |
| --- | ---: | ---: | ---: |
| 1207 | .008269986 | .783703 | .009608 |
| 1197 | .009064043 | .783710 | .010492 |

The activation intervals have width below 5 × 10⁻¹⁰ in
the replay. The mean estimates in the table have truncation
and display allowances .000025 and .000051 respectively.
These work means assume the exchange probabilities are
known. The count budgets of the message test cover
different instruments. The cost of the mark alone far
exceeds the activation debit. The source pays the activation.
The mark and phase use external controls. No cost for
resetting the apparatus is inferred.

## Bound before propagating the field

Let m be the root probability on the isolated line and
w the squared overlap lower bound with the uniform position
superposition at the held field vacuum. Projecting on the
root gives a normalized field within trace distance
√((1−w)/m) of that vacuum. Indeed the projection onto root
with field orthogonal to the vacuum annihilates the
comparison ray.

Compare evolution from that vacuum with the generator
at the root on both positions, retaining exchange. Put
d = s₁−s₀ for the two field shifts and V for static prices.
On the comparison trajectory the difference of generators
has norm β times the absolute tip amplitude, where

    β² = (V₁−V₀ + Σ θᵢ dᵢ²)² + Σ θᵢ² dᵢ².

The two terms are the vacuum and one-quantum parts.
The ideal tip amplitude has magnitude sin(gt) up to
count two without a pulse. With a π pulse it retraces
sin(g(2−t)) on the second interval. The requested
receiver has certainty in each ideal trial. Integrating
the norm difference along the comparison trajectory
gives final vector error bounded by β/g or
2β(1−cos g)/g. Squaring bounds failure, since the ideal
failure amplitude vanishes. Add the initial trace distance
and multiply success by the lower bound on m. The two
arrival floors at 1207 are .40602 and .42050 rounded
down. At 1197 they are .40815 and .42266. Their sums
beat 1.5 times the upper bound on m before any label
calibration error.

## Propagate both branches independently of the forecast

The [ground calculation](../joint_price/ground.py) supplies
a trial vector with sine error η. Rotate its global phase
to give vector distance at most √2 η. Apply the root
projection without normalization. Free evolution and the
phase preserve vector error. For a computed vector v and
a total distance bound e, every effect and every Hermitian
contraction has expectation error at most e(2‖v‖+e).

Use ten field directions with at most five total quanta.
Let P denote this subspace and K = PHP. On each quarter
count δ form the degree 14 polynomial with coefficients
v₀, vⱼ = −iδ K vⱼ₋₁/j in powers of the fraction of that
interval. Start the next piece at its computed endpoint.
For each interval add to e

    ‖v₁₅‖ + δ Σ_{j=0}^{14} ‖(I−P)H vⱼ‖/(j+1).

Apply the exact unitary propagator to the difference
between the polynomial derivative and its Schrödinger
derivative and integrate. All internal terms except the
last power cancel. Each exterior term integrates with
weight 1/(j+1). The exterior norm includes one quantum
in any omitted mode and the creation terms above the
total cutoff, as in the [stationary bound](../joint_price/SPECTRUM.md).
The [tests](test_carrier.py) independently embed the
projected calculation in a larger space with both types
of error and compare with a direct matrix exponential.

The norm inequalities hold in exact arithmetic. The replay
uses floating point inputs and linear algebra. The bounds
cover state and propagation truncation. No interval proof
of machine rounding is assumed.
