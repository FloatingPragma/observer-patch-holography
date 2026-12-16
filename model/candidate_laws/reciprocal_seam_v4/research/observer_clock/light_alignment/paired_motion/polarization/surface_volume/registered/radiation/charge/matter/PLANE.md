# Do charge and motion use the same depth?

**Separate plane probes can agree exactly while predicting
different charging costs.** Within a single-cycle family a
joint work reading fixes the common order up to reversal.
It allows two surface observers to recover the first change
in a charged threshold as the field price rises from zero.

[Surface calculation](plane.py) · [Full interaction](BOX.md) ·
[Tests](test_matter.py) · [Scalar identities](Surface.lean)

## What is supplied?

Take the [fully enrolled owner product](../FIELD.md) with
horizontal phases x,y and depth phase z on a periodic grid
of N cells, depth L. Each up owner has two rails, each with
two fermion slots. A unit excess counts one lower with electric
change −3 in thirds. Subtract two occupations per up owner.
Return the net excess uniformly to the up owners. The opposite
owner sublattice still participates in the field solve.

Allow the equilibrium gradient field of each number configuration.
The horizontal incidence symbol has diagonal 3 and off-diagonal
of magnitude |1+exp(ix)+exp(iy)|. Adding δ = 2−2 cos z to
each diagonal and inverting gives the up-owner response

    G = (3+δ) / [(3+δ)² − |1+exp(ix)+exp(iy)|²].

At total momentum zero the reference removes the entire source,
so set G(0) = 0. For the unnormalized Fourier transform ρ of
excess number the electric work is

    V = (κ/N) Σ_q G(q) ρ_q† ρ_q,        κ = 9χ.

This is the positive squared field norm. It retains the self
term and every interaction. There is no separate holding energy.
The store rule and instantaneous field relaxation are assumptions.
The [local exchange](../BOUND.md) uses a different dynamics.

Use Pauli matrices τ on rails and σ on spin slots.
Take Γᵢ = τ₁ ⊗ σᵢ and β = Γ₄ = τ₃ ⊗ I.
Each squares to identity and distinct ones anticommute.
Write c = √(2/3). The free current is the number-conserving
second quantization of

    h(p) = u Γ₁ + v Γ₂ + c sin z Γ₃ + [r+c(1−cos z)] β
    u = (sin x−sin y+2 sin(x−y))/(3√6)
    v = (sin x+sin y)/(3√2)
    r = (3−cos x−cos y−cos(x−y))/3.

Every entry has finite range and vanishes at p = 0.
The even Wilson term lifts the other zeros. It explicitly
distinguishes rails. Its sign and magnitude are design choices.
The squared leading speed is [x²+y²+(x−y)²]/9 + 2z²/3,
matching the two long waves of the field per agreed interval.
This matches free speeds by construction. The recoil of a
dressed charge requires a separate measurement.

## The first change in the charged threshold

Let ε be the Euclidean length of the four entries and b their
unit vector, with b₀ = 0. The free levels at p ≠ 0 are ±ε,
each twice. Fill all negative modes. The zero shell has four
slots, with occupation two for neutral, three for addition and
one for withdrawal. Let Pₚ be the occupied one-body projector,
(I−bₚ · Γ)/2 away from zero.

For a determinant the mean of ρ_q† ρ_q at q ≠ 0 is

    Σₚ tr[Pₚ(I−Pₚ₋q)].

Indeed transferring a filled orbital into an occupied one
gives zero. The distinct hole and final orbital labels are
orthogonal. Terms away from zero are 1−bₚ · bₚ₋q.
The two terms touching zero sum to
2 + b(q)₄ tr(P₀ β), since the three odd entries cancel.
Within the free lowest subspace the operator has no quartic
term on the zero slots. Such a term would require q = 0.
Contracting the filled orbitals therefore gives precisely
a scalar plus a one-body term on those slots.

Put k = κ/N and write the compression as

    C + m dΓ₀(β)
    C = k Σ_q G(q) Σₚ (1−bₚ · bₚ₋q)
    m = k Σ_q G(q) b(q)₄.

Here dΓ₀ sums β on the occupied zero slots. The neutral
minimum is a = C−2m. Each charged minimum is C−m.
Thus m is the linear contribution to each threshold.
The finite free complement gap bounds the eliminated terms
by order κ² near zero for each fixed grid. The [full
bound](BOX.md) retains them at the actual price. Reversing
the even term exchanges rails and changes the sign of the
coefficient. The cost uses its magnitude.

Along growing cubes m/κ converges to the corresponding
normalized three-dimensional integral. Near zero, G is
bounded by a constant times 1/|p|² by the positive quadratic
form in its denominator. The even numerator of b₄ vanishes
quadratically and ε linearly. Hence G b₄ is O(1/|p|).
On a grid of side L the shell at grid radius j has O(j²)
points. The contribution through radius ηL is O(η²+η/L).
Away from zero the usual Riemann sums converge. The integral
is strictly positive because the factors are positive on
an open set. This orders the limits by taking the derivative
at zero price first. The finite error bounds give no uniform
exchange of these limits.

## Two surface spectra

Allow a calibrated plane source and return measurement at each
horizontal phase. On the free signed current read the four
rail and spin spectral weights at plane zero. Form the signed
sum weighted by β/4 and the sign of the energy, assigning zero
to unresolved exact zero modes in the mathematical reader.
The assumed reader separates all nonzero modes from zero.
For an observed energy E the identity

    E² = u²+v²+r²+2c(c+r)(1−cos z)

recovers cos z. Weight by the Chebyshev polynomial Tⱼ of this
value. The trace of β h/ε divided by four is b₄.
The measured moment is therefore

    Aⱼ = mean_z b₄(z) cos(jz).

On the field instrument launch the two horizontal eigenchannels
separately. Their surface stiffness measures have nodes
λ = 3 ± |1+exp(ix)+exp(iy)| + δ. Infer cos z by subtracting
the known horizontal eigenvalue. Weight each branch by
Tⱼ(cos z)/(2λ) with the uniform return rule at total zero.
This gives

    Bⱼ = mean_z G(z) cos(jz).

These probes require access to signed free responses and to
the field stiffness at the boundary. The [implementation](plane.py)
diagonalizes the two instruments in position along depth and
uses only the plane weights. The response assumptions include
their moment precision. They are additional to the v4 charge
and contact readings.

For a common order both arrays are real Fourier coefficients
of even functions on the same cycle. Thus Σⱼ Aⱼ Bⱼ over
j = 0 through L−1 is mean_z G b₄. Average over horizontal
phases and multiply by κ. The direct calculation instead uses
all three momentum coordinates. With absolute moment errors
at most εₘ the product error per term is bounded by
εₘ(|Aⱼ|+|Bⱼ|+εₘ) on the reported values.

## The missing comparison

Conjugate the material cycle by a permutation fixing plane
zero, with identical relabelling at every horizontal site.
All its surface returns are unchanged, at every time. Keep
the electric cycle fixed. For example, on side seven let the
material step skip to the second electric neighbour. In the
direct sum this replaces b₄(x,y,z) by b₄(x,y,2z). The linear
cost changes from .02111072 to .02171180. The two separate
plane spectra still coincide with the previous pair.

Require one extra operation. Use a neutral carrier that can
book the same material step starting from the plane. Choose
a uniform number of steps from zero through L−1. Separate
two opposite test charges by the next step from that booking,
with zero field initially and no material current during the
work stroke. Return the field work report to the plane.
Subtract the matched blank operation. This assumes a faithful
actuator and recovery of the work record, including at the
unseen bookings. A plane with passive return access alone
does not supply this operation.

Let B̄ⱼ be Bⱼ averaged over horizontal phases. For electric
separation j the field cost is 2κ(B̄₀−B̄ⱼ). This follows by
squaring the difference of the two source phases. It is
smallest at one step among distinct bookings. For clarity,
each nonzero horizontal eigenvalue w gives the periodic
Green sequence proportional to tʲ+tᴸ⁻ʲ, where 0 < t < 1
and t+1/t = 2+w. Substitution solves the second difference
equation with positive normalization. This sequence decreases
strictly up to the middle. At w = 0 removing the uniform mode
gives the difference j(L−j)/(2L), by the same equation.
Removing the other constant at total zero leaves all
differences unchanged.

A wrong edge therefore increases the uniform mean by at least
2κ(B̄₁−B̄₂)/L for L ≥ 4. A single cycle using only nearest
edges follows one orientation throughout. At L = 3 these
are already the only choices. The two readers accept only
when their work interval intersects the aligned prediction
and lies strictly below the lower bound for any wrong edge.
The [independent solve](test_matter.py) checks all 24 directed
cycles on five layers. Only the two orientations pass.
These arguments assume one hidden cycle with common horizontal
labels. They leave more general memories and extra hidden
channels tied whenever the readings coincide.
