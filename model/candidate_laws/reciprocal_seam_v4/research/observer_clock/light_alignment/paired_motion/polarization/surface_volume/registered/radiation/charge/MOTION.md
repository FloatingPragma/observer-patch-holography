# What happens when the same lower moves?

**A fixed schedule of sharp vertical exchanges radiates
energy growing at least linearly with distance.** An
alternative exchange carries the equilibrium field
without exciting waves. Its recoil measurement excludes
the electrostatic cost as its sole relativistic rest
energy under the common clock calibration.

[Work calculation](train.py) · [Autonomous test](release.py) ·
[Reserved observations](https://github.com/FloatingPragma/observer-patch-holography/commit/c329ddbe0aa27ff9d4305e473ec361e78fdd2478f)

## A train of local transfers

Use the [product field](FIELD.md) with no depth boundary.
Start with zero difference field and count the writes
from the first booked transfer. The resulting difference
is a lower separated from its original charge reference.
If starting instead with its equilibrium field, the
initial longitudinal field changes the static cost.
The wave calculation is unchanged.

At a fixed horizontal owner let μ be its unit spectral
measure for L = DDᵀ. Use horizontal eigenvalue λ,
vertical angle k, δ = 4 sin²(k/2) and v = 2(λ+δ)/3.
One vertical electric impulse projects with squared
fractions δ/(λ+δ) on the static sector and λ/(λ+δ) on
the mixed wave. This follows by resolving the side
row (√δ, −√λ). The wave rotates through
ω = 4 asin(√v/4). Use the centred work invariant
in [the delivery measurement](FIELD.md).

Move a single lower by N consecutive upward transfers
on one column, with b complete writes between successive
transfers. Let F_N(x) = |Σ exp(ijx)|² for j = 0 to N−1.
Expanding the final squared norm gives the work

    W = (1/12) ∫ [δ F_N(k) + λ F_N(k−bω)]/(λ+δ)
                    dμ(λ) dk/(2π).

Indeed, two translated unit electric launches s layers
apart have phase separation sk. On the wave ellipse
the normalized real inner product of a launch with
its evolution through sb writes is cos(sbω), from
the invariant rotation. The odd part integrates to
zero. This calculation includes the work returned
at a jump onto a pre-existing field.

### Why changing the fixed spacing cannot cure the loss

For λ > 0 put φ(k) = k−bω. Then φ increases by 2π
over a full period, allowing local reversals.
Differentiation gives

    |ω′|² = (2/3) sin² k / [(λ+δ)(1−(λ+δ)/24)] ≤ 2/3.

The denominator increases with λ up to λ+δ = 10
and δ(1−δ/24) ≥ sin² k. Integrating a primitive gives
the mean of F_N(φ)φ′ equal to N. Since F_N ≥ 0,
its unweighted mean is at least N/(1+b√(2/3)).
Also λ/(λ+δ) ≥ λ/10 and ∫ λ dμ equals the horizontal
degree r of the owner. Thus

    W_wave ≥ r N / [120(1+b√(2/3))].

This applies to both named owners, with r = 3, even
on the repeated irregular chart. A fixed finite
initial wave cannot cancel the growing norm by
the triangle inequality. The exclusion concerns
sharp scheduled transfers through initially undriven
space. Other source profiles require their own test.

### Exact uniform check

| Transfers | Every write | Every second | Every third |
| ---: | ---: | ---: | ---: |
| 8 | .558560 | .265160 | .328926 |
| 16 | 1.074911 | .453590 | .577506 |
| 32 | 2.106541 | .828589 | 1.066486 |
| 64 | 4.169727 | 1.577698 | 2.043821 |
| 128 | 8.296098 | 3.075370 | 4.000174 |

The [integer calculation](train.py) evaluates every
lag s > 0 without sampling the singular point. Write
X = λ+δ−5, m = 2sb. The correlation is the mean
of cos(sk) times

    1 + λ [T_m((7−X)/12)−1]/(5+X).

Here T_m(cos θ) = cos(mθ). The constant integrates
to zero and division is exact since T_m(1) = 1.
The initial scaled polynomials 2 and 7−X and the
recurrence Pₘ = (7−X)Pₘ₋₁−36Pₘ₋₂ give
Pₘ = 2 × 6ᵐ T_m((7−X)/12).

In the regular honeycomb bands λ−3 takes the two
signs of |1+exp(ix)+exp(iy)| with equal weight.
Its even moment of order 2j is
Σ binomial(j,k)² binomial(2k,k) by expanding the
two powers and matching phase counts. Odd moments
vanish. Expand X = λ−3−2 cos k in the polynomial,
using the vertical angle for k here. The vertical
mean of (−2 cos k)ⁱ cos(sk) is
(−1)ⁱ binomial(i,(i−s)/2) on integral admissible
indices and zero elsewhere. The [test](test_energy.py)
compares all three spacings with an independent sum
over three angles at six transfers.

## Exchange with the equilibrium field

On a capped product project the full electric jump
onto the gradient space by Bᵀ(BBᵀ)⁻¹B. This preserves
the exact charge change and sets the wave increment
to zero. Among jumps with this charge change it is
the unique minimum-norm one by orthogonality. A reverse
exchange subtracts the same field. On the original
fixed-exterior tree the allowed gradient projection
is identity on the internal edges. On cycles this
rule requires distant simultaneous changes, so it
does not supply a local causal implementation.

Apply all selected v4 exchange terms simultaneously
on a path. In the basis of charge position with its
equilibrium field the generator has diagonal electric
prices U and kinetic term g times the path Laplacian.
Here g = π/4. The resting switch setting has no kinetic
term. The price is calculated from the field, with
no added mass term. Each location has a different
charge record. Thus a diagonal electric reading
averages the corresponding fields with the measured
location probabilities.

On the gated height-six trial the [generator](release.py)
uses full product solves for all eight equilibrium fields.
The reader predicts using [horizontal solves](FIELD.md)
and independent price and exchange calibrations. Switch
on the whole column for three writes and then switch off.
Both starting sites have two available neighbours.
Switch-on work is 2g. Switch-off recovers the final mean
kinetic energy. The difference pays the measured change
of static energy.

| Column | Initial price | Stay probability | Final price | Recovered work |
| --- | ---: | ---: | ---: | ---: |
| 1597177764 | .02903717 | .11837768 | .02964639 | 1.57018711 |
| 1597177413 | .02966053 | .11830903 | .03024198 | 1.57021487 |

For both homes all occupation errors are below
3 × 10⁻⁷ and all eight electric errors are below
9 × 10⁻⁷. For a price interval of width p and
exchange width w, the generator error is bounded
by (p times the largest squared field norm + 4w)/2.
Integrate the difference of the unitaries for
three counts. Twice the resulting norm bound
bounds the occupation sum error. Multiply by
the largest absolute column reading for an electric
error. Add the separate count or rounding allowance.
The propagated radii are below .000023 for each
occupation and .000019 for electric readings.

## Infer inertia without a static signal

Use the infinite product with repeating columns
and one active lower. Assume the equilibrium-field
rule and exclude isolated columns of infinite cost.
The horizontal operator, including the static prices,
commutes with vertical translations. In one arm add
the vertical kinetic term g(2I−T−T†), where T shifts
the lower by one layer. The other arm retains only
the horizontal operator. Their relative unitary is
purely vertical even on the defective chart. This
comparison requires a coherent switch. It cancels
the common horizontal work and phase.

At either named column prepare a sine envelope
√(2/(L+1)) sin(πj/(L+1)) exp(ikj) on j = 1 to L,
zero elsewhere, with L = 8191 and k = π/16.
The observed quadratures at time t = 4 measure
the average of exp(−2igt(1−cos q)) over its vertical
momentum distribution. The generator calculation
pads to 16384 sites. The periodic image is beyond
8192 nearest-neighbour hops. Expanding the unitary
with the constant phase removed bounds the wrap
error by twice the tail of (2gt)ʲ/j!, below 10⁻¹².

The mean of 2−2 cos(q−k) is
w = 4 sin²(π/(2L+2)) by the sine eigenvector.
Symmetry cancels the odd part of the linear phase
difference. Its mean magnitude after averaging
the signed linear term is at most gtw. The mean
squared phase difference is at most 4g²t²w by
the chord bound for cosine. The distance from the
central phasor is therefore at most
w(gt+2g²t²). Take the arcsine for its angular
allowance. Add the [two-quadrature count radius](../read.py)
and divide by 4t sin²(k/2). The native AB calibration
selects the short branch and supplies the upper g
used in this bound. Both independent rate intervals
contain the contact prediction.

Let E(k) be the lowest energy at vertical phase k.
The test for a common massive dispersion is

    E(k)² = E(0)² + c²k² + o(k²).

The wave measurement uses layer indices and the
[bottom impulse](FIELD.md) to infer c². The measured
electric change resolves the branch 0 < γ/9 < 8/10
required for the two-step mixed band. The exchange
rule gives E(k)−E(0) = 2g(1−cos k), so the required
rest term is c²/(2g).

| Home | g from recoil | c² from field | Required rest term |
| --- | ---: | ---: | ---: |
| 1597151118 | .785367–.785435 | .6666663–.6666671 | .424393–.424430 |
| 1597151106 | .785366–.785434 | .6666663–.6666671 | .424393–.424431 |

The point of comparison is the same vertical
coordinate and count on both instruments. A change
of length unit cancels out. A change in the relative
clock rate would alter the comparison. The inference
uses the model's cosine law to recover a derivative
from a finite pitch. No kinematic fit alone identifies
a physical electron.

On the uniform infinite product E(0) equals the
[uniform field cost](ISOLATE.md) since the constant
horizontal band has zero kinetic threshold. The
discrepancy persists even when oscillators can recoil
in the [fully coupled alternative](BOUND.md).
