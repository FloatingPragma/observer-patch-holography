# What controls the unmeasured field modes?

The [line calculation](ground.py) uses a trial vector in a
finite space. Its error calculation includes every omitted
mode and all higher occupations. The inequalities in this
file hold in exact arithmetic. The replay evaluates their
inputs with floating point arithmetic. The reported intervals
bound truncation and the stated measurement errors. They
are not interval enclosures of rounding error.

[Experiment](README.md) · [Action](../../../../openwave/local_energy/COMMON.md) ·
[Field columns](bath.py) · [Three acquisitions](../../../../openwave/joint_field/ENERGY.md)

## Translate each electric sector

Use χ = 1/108, C the oriented face incidence, A the
diagonal areas, B = C A⁻¹ᐟ²/3 and K = BBᵀ. The
[frequency certificate](../pair_source/PULSE.md) gives
1/400 ≤ λ ≤ 4/3 for every positive eigenvalue of K.
On each such axis take θ = 2 asin(√λ/2), so θ ≥ 1/20.
Let P project onto the kernel of Bᵀ and uₘ denote the
orthonormal positive axes. The [static calculation](../pair_source/FIELD.md)
identifies P with the gradient projection on this chart.

Write F for the connector with both roots occupied and
Jᵢ for the signed full link write toward a tip. At a
location word x of zeros and ones the static price is

    Vₓ = χ ‖P(F + Σᵢ xᵢ Jᵢ)‖².

Use translated field coordinates in which every exchange
flips one bit. This is possible on these paths because
a return restores the entire write and the two writes
commute. A transverse electric increment y with zero raw
flux on axis m has free comparison χy². The principal
generator weights this by θ/sin θ. Hence its displacement
in oscillator units is √(χ/sin θ) y. On each mode choose
the phase so the writes are real. Use the same midpoint
origin for every word. Set

    aₘᵢ = √(χ/sin θₘ) uₘ · Jᵢ,
    sₘₓ = Σᵢ (xᵢ−1/2) aₘᵢ.

After subtracting the common oscillator zero the operator
on words and all modes is

    H = g Σᵢ (I−Xᵢ) + diagₓ [Vₓ + Σₘ θₘ (bₘ+sₘₓ)†(bₘ+sₘₓ)].

Here b annihilates an oscillator and X flips a location
with its reciprocal write. The finite direct sum of
displaced oscillators has compact resolvent since there
are finitely many strictly positive frequencies. The
bounded exchange preserves self-adjointness, the form
domain and compact resolvent. The construction retains
the reciprocal charge constraint. On a bridge write
with no transverse projection it reduces to the ordinary
exchange and electric prices with a free spectator field.
With exchange off it retains the exact integer free steps.
Continuous simultaneous exposure can give earlier effects
than the ordered rule. The registered v4 predictions
on a changing release schedule do not transfer to it.

## A floor for the second price

Let N = Σ θ b†b, mₓ = Σ θ sₘₓ², hₘₓ = θₘ sₘₓ,
Dₓ = Vₓ+mₓ, c = mean Dₓ and r = max |Dₓ−c|.
Write Φ(h) = b(h)+b†(h). Split the word space into
the uniform ray and its orthogonal complement. On the
first diagonal block H equals N+c because the mean
force vanishes. The exchange on the second block is
at least 2g. On each word,

    |⟨Φ(hₓ)⟩| ≤ 2 √(mₓ ⟨N⟩) ≤ ⟨N⟩/2 + 2mₓ

for unit inputs, by Cauchy–Schwarz. This bounds the
second block below by N/2 + c + 2g−r−2 max mₓ.

Let R be the coupling out of the uniform block. Its
squared norm on a unit oscillator vector is at most
the word average of ‖(Dₓ−c+Φ(hₓ))ψ‖². Use

    ‖b(hₓ)ψ‖² ≤ mₓ ⟨N⟩,
    ‖b†(hₓ)ψ‖² = ‖b(hₓ)ψ‖² + ‖hₓ‖².

The squared norm of Φ(hₓ)ψ is at most three times
the annihilation square plus 3/2 times the creation
square. Combining this with the scalar part costs at
most 5/4 times the field bound plus 5 times the scalar
square. Thus R†R ≤ A₁ N + A₀ in form sense, with

    A₁ = (45/8) mean mₓ,
    A₀ = 5 Var(Dₓ) + (15/8) mean ‖hₓ‖².

Bound the two off-diagonal terms below by subtracting
R†R/z from the first block and z from the second,
z = 3g/2. Exclude only the uniform word times vacuum.
In its orthogonal complement the uniform block has
N ≥ 1/20. The code checks 1−A₁/z positive. The
min–max principle puts the second price at or above

    L = c + min((1−A₁/z)/20 − A₀/z, 2g−r−2 max mₓ−z).

Finding any trial price E below L therefore isolates
a single ground ray.

## Count the entire residual

Orthonormalize the force columns and their successive
products with diag θ. Denote the retained frame by U.
The separate calculations take ten directions for a
single contact and seven blocks of two directions for
two contacts. Retain states with total occupation at
most five. This gives 6006 and 46512 components
respectively. An eigensolver supplies a unit trial ψ.
No eigenvalue of a discarded sector is assumed large.

The residual (H−E)ψ, E = ⟨H⟩, splits orthogonally into
three parts. The first is the ordinary finite residual.
In each word the second has one quantum outside U.
Its coefficient vector is

    (I−UUᵀ) [(diag θ) U b ψₓ + hₓ ψₓ]

where b now lists the retained annihilators. Keep both
terms before taking the norm. The third is one extra
quantum above the cutoff in U. With v = Uᵀhₓ and t the
top part of ψₓ, its square is ‖v‖² ‖t‖² + ‖b(v)t‖².
No other term of H can leave the trial space.

If the three squares sum to R², the ground price lies in

    E − R²/(L−E) ≤ E₀ ≤ E.

Indeed (H−E₀)(H−L) has nonnegative expectation, and
expansion gives the [variance inequality](Price.lean).
The norm outside the ground line is at most R/(L−E)
by applying the spectral theorem to the residual.
This bounds the error on any event probability. The
[tests](test_joint_price.py) also lift a one-direction
trial into two separate oscillator factors and evaluate
the full residual directly.

## Measure the same work by other instruments

On fresh copies of the trial state compare the occupied
word and, separately, the negative sign of each full
exchange. The first gives the mean static price and each
negative frequency contributes 2g times that frequency.

For the field, stop the exchange and compare projected
electric second moments after zero, one and two free
visits. Subtract the same vacuum background each time.
On an axis let d = 2 cos θ. Use its three reported excesses
S₀,S₁,S₂ to price the transverse part,

    χ (θ/sin θ) [S₀+(2−d²)S₁+S₂]/(2λ).

The [receiver calculation](meters.py) obtains the moments
using the quadrature with annihilation coefficient
√(λ/(4χ sin θ)) exp(−i(n+1/2)θ) on b+sₓ. Its cosine
and sine parts give the original staggered shears.
The real trial has zero imaginary pair moment. After
vacuum subtraction the constant and twice-frequency
parts predict a fourth reading by
S₃ = S₀ + (d²−1)(S₂−S₁). The largest discrepancy on
the replay is below 10⁻¹². The sum of the three work
terms agrees with the trial price within 10⁻¹². This
is a mean-value test, with no sampling allowance for
the separate quadrature apparatus. The finite-count
comparison uses [the control memories](SUPPLY.md).
