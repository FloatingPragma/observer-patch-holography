# Is there a stable charge reading in a finite three-dimensional volume?

**A transfer from one plane has positive weight on an isolated
lowest frequency, for addition and for withdrawal.** The proof
covers all the fermion configurations on the regular periodic
products of sides three, four and five. It bounds the corrections
to the [initial slope](PLANE.md) at the full electric price.

[Ball calculation](box.py) · [Clock counter](gate.py) ·
[Scalar identities](Surface.lean) · [Small exact comparisons](README.md)

## Observable bounds

Use the [signed current and the store](PLANE.md) there, total size
N and electric coefficient κ within .000004 of 1/12. Each observer
starts in the neutral ground space. In either spin slot, add on the
positive rail or withdraw on the negative one. Use the normalized
uniform lateral mode on plane zero. Resolve the work relative to the
initial reading on a duplicate neutral sample. The charge changes
by one signed lower. A blocked trial stays in the denominator.

| Side L | Lowest work | Separation within each sector | L times probability on the lowest line |
| ---: | ---: | ---: | ---: |
| 3 | .01840–.02359 | > .03680 | > .9933 |
| 4 | .01686–.02832 | > .03373 | > .9761 |
| 5 | .01211–.03850 | > .02424 | > .8996 |

Work is in angular units per agreed field interval. A plane
overlaps a uniform depth mode with probability 1/L. The opposite
rail gives zero weight on this line. Both results concern the
specified ground preparation and time-independent generator.
No clock noise, external bath or transverse photons enter.

## Separate all the other configurations

Subtract the common filled free energy. Write F for the resulting
nonnegative free generator and V for the positive field work.
P projects onto the filled negative modes with arbitrary occupation
at zero momentum in the specified number sector. Use Q = I−P.
The nonzero free energies are ±εₚ and d is a lower bound on
the positive ones.

The [compression](PLANE.md) gives the neutral lowest trial energy
a, a simple level. The next level is a+2m. Each charged sector has
a lowest doublet at a+m and another at a+3m. Put s = a+3m.
Check s < d before using the argument. All P vectors have total
momentum zero since each nonzero momentum is filled twice.
States at different total momenta cost at least d even with V.
At total momentum zero, Q costs at least 2d. A single excitation
of nonzero momentum cannot conserve total momentum.

For energies E ≤ s eliminate Q by solving its equation. The
correction subtracted from PVP is positive and bounded above by

    PVQ (QFQ − s)⁻¹ QVP

on this momentum block. Indeed QVQ ≥ 0 and inversion reverses
the positive ordering. The following bound on the quadratic
form uses one normalized Slater determinant in P. It holds for
every choice of its occupied zero orbitals.

### One changed orbital

Use k = κ/N and the four-component unit vectors bₚ of
[the current](PLANE.md), b₀ = 0. Write Pₚ for the occupied
one-particle projector of the trial determinant, with P₀ arbitrary
of the appropriate rank. At p ≠ 0 put

    hₚ = Σᵤ G(p−u) bᵤ
    tₚ = √(|hₚ|² − (bₚ · hₚ)²).

Contracting one occupied orbital in the density product gives
the off-diagonal matrix element of −2k Σᵤ G(p−u) Pᵤ. The direct
contraction has zero transfer and the one-body self term is
scalar. Equivalently differentiate Σ G(q) tr[Pᵤ(I−Pᵤ₊q)]
under an occupied-to-empty rotation. After dropping scalars
the matrix is

    k [hₚ · Γ + G(p) (I−2P₀)].

Only the part perpendicular to bₚ couples the bands. Its operator
norm is tₚ by anticommutation. The second matrix in parentheses
is a reflection. Taking the two occupied columns gives the bound

    R₁ = 2k² Σₚ≠₀ (tₚ+G(p))² / (2εₚ−s).

A single change confined to momentum zero stays in P.

### Two changed orbitals

For q ≠ 0 put X(p,q) = tr[Pₚ(I−Pₚ₋q)] and ε₀ = 0. Define

    S(q) = Σₚ X(p,q)
    T(q) = Σₚ X(p,q) / [2(εₚ+εₚ₋q)−s].

The two terms touching zero in S sum to
2 + b(q)₄ tr(P₀ β), at most 2+2b(q)₄. They have the same
denominator in T. All other terms are 1−bₚ · bₚ₋q. Thus both
sums are even in q and have explicit simultaneous upper bounds.

For occupied i,j and empty u,v the double-change matrix element
is a direct amplitude minus its exchange. The direct amplitude
is 2kG(q) times the two spinor overlaps at opposite transfers.
This follows by moving the two annihilators to the right in
the density product and using both orders of the pair.
Sum the square over ordered i,j,u,v with factor 1/4.
Bounding the square by twice each square and relabelling the
exchange leaves the sum of direct squares over all ordered
indices. Including repeated indices only increases the bound.
For single-transition costs x,y ≥ d use

    1/(x+y−s) ≤ [1/(2x−s) + 1/(2y−s)]/2.

The two sums factor, giving

    R₂ = 4k² Σ_q≠₀ G(q)² S(q) T(q).

No higher change occurs in one application of V. The scalar
[Lean identities](Surface.lean) check the reciprocal inequality's
numerator and the exchange square. The operator proof is informal.

### Return to the full space

Use R = R₁+R₂. Any one- or three-particle vector on the four
zero slots is a determinant. For three, choose the orthogonal
complement of its one empty direction. A normalized two-particle
vector is a combination of at most two orthogonal determinants.
Indeed split off the terms containing the first orbital. They
are one exterior product. The remainder on three slots is
another. Cauchy therefore bounds the neutral correction by 2R
and each charged correction by R.

The min-max principle gives upper bounds from P. Completing
the square in the Q coordinate shows that the number of
energies below any E ≤ s equals the number below E of the
compressed matrix with its correction at E. Thus

    a−2R ≤ E₀ ≤ a
    a+m−R ≤ E± ≤ a+m
    m−R ≤ E±−E₀ ≤ m+2R.

The next neutral level is at least a+2m−2R and the next
charged level is at least a+3m−R. The two lowest charged
states are degenerate. Complex conjugation followed by iσ₂
on spin reverses momentum and spin, preserves V and squares
to minus identity for odd total number. It maps each vector
in the level to an orthogonal partner. The bounds above
exclude further degeneracy.

A coarser estimate replaces each denominator by 2d−s.
At side five this costs more than .0237 in a charged sector,
larger than m. Resolving the actual transition energies reduces
R below .00880. At side six the trial ceiling exceeds .776
and the smallest single excitation costs about .527. The
comparison to other momenta already fails. This gives no
conclusion about stability at that size or in a continuum.

An [independent calculation](test_site.py) builds the
108-orbital current on side three in position space and
solves for the electric field on all 54 owners. At κ = 1/12
the number covariances give a = .05598910 and a+m = .07612043.
Summing the actual antisymmetrized transitions with free
denominators shifted by s gives .00068553 for the neutral
trial determinant and .00067835 for each charged trial.
All three are below the single-determinant bound R = .00172585
rounded up. These checks test the coefficients, including the
exchange signs. The bounds above cover arbitrary superpositions.

## Why can a surface transfer see the level?

Inversion with β acting on the rails commutes with the generator.
The neutral trial minimum has both negative slots filled.
The other neutral trial with the same parity fills both positive
slots, costing 4m more. The mixed choices have opposite parity.
The charged low doublet and the higher one likewise have opposite
parities. The same separation bounds in each parity block fix
the parity of the exact lowest spaces.

For normalized lowest vectors let e₀ and e₁ bound their squared
Q norms in the neutral and charged sectors. Squaring the inverse
in the eliminated component costs at most one more inverse
distance to 2d. Thus take

    e₀ = 2R/(2d−a)      e₁ = R/(2d−a−m).

The neutral component on the higher same-parity determinant
has amplitude at most b = 2R/(4m) by the compressed equation.
The projection of the charged doublet into its two trial
directions has smallest singular value at least √(1−e₁).
The zero-momentum creation or withdrawal leaves the nonzero
modes unchanged. It takes the main neutral determinant to a
unit vector in the charged trial doublet and kills the other
same-parity determinant in the chosen rail. The Q contributions
can therefore reduce the transition amplitude by at most
√(e₀ e₁). The lower bound on its square is

    [√((1−e₁)(1−e₀−b²)) − √(e₀ e₁)]².

Check positivity before squaring. In the plane transfer only
the zero-depth-momentum component can reach the doublet, with
amplitude 1/√L. Inversion forbids the other rail. This proves
the weight claim including the geometrical dilution.

## A finite clock test

Here is a proposed work reader chosen after the spectral calculation.
Require a coherent store transfer, a neutral reference and a clock
with 1,024 equal subdivisions per field interval. Use a uniform
superposition of M = 2³⁰ delays. In arm j evolve the successful
transfer for j subdivisions and the neutral reference for M−j.
The common factor from the reference leaves the phase of the work
difference. Fourier analyse the delay register and count the
outcomes between zero and 1/24. Count failures as misses. This
is a finite instrument specification. The [calculation](gate.py)
bounds its output without simulating a billion arms.

No phase aliases into this band. Each free one-body norm is below
4 by the four entries, and G(q) < 4 for q ≠ 0 on these grids.
For the latter bound a nonzero horizontal phase has at least two
of x,y,x−y nonzero with 1−cos at least 1−cos(2π/5).
A nonzero vertical phase has δ ≥ 2(1−cos(2π/5)). Apply the
two electric bands. The free spectral width is at most 16N.
The electric term is at most 16κN by the squared number cap.
Together they are below 18N < π × 1024.

Every lowest outcome lies at least .003 inside the window.
Every higher transferred outcome lies at least .003 outside
since its work is at least 3m−R. In Fourier bins this guard is
at least 500. For true location y and bin j at wrapped distance
x > 0 the geometric sum gives probability at most 1/(4x²),
using |sin(πx/M)| ≥ 2x/M up to M/2. Summing the two tails
costs at most 1/(2 × 499). The selected rail must therefore
give more than .3307, .2437 and .1797 per attempt on sides
three, four and five respectively. The opposite rail gives
less than .0011 on each. Both observers need the stated clock
and control fidelity. This prediction has no archived test yet.
