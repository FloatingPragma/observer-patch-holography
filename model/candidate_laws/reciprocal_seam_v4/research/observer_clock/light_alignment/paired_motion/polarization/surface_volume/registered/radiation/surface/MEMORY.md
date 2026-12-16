# How much depth can two surface records distinguish?

**An exact retarded rule on two arrays of surface size
gives the layered gate readings at every stop.** A
bounded number of linear memory variables per horizontal
mode cannot do this for arbitrarily large depth. The
amount of history is part of the construction.

[Surface reader](memory.py) · [Volume check](test_memory.py) ·
[Geometry and records](README.md)

## Remove the unobserved layers

Use Laplacian L, area A and face source r = Cj with C
the oriented face by seam incidence. In the layers away
from the chart a horizontal wave with angles x,y sees

    g = 2[3 − cos x − cos y − cos(x−y)].

Apply a positive memory rate v. The two sides of the
central layer have equal potentials by reflection.
In the region starting at distance two the equation
for (L+vA)u = r is

    (2+g+4v/3)uₖ = uₖ₋₁ + uₖ₊₁.

Let q = exp(−2 asinh(√(g+4v/3)/2)). The decaying root
satisfies q + 1/q = 2+g+4v/3. At infinite depth the
second value equals q times the first. At period D ≥ 4
the first values at 1 and D−1 agree. Between them the
solution is proportional to q^(k−1)+q^(D−1−k), so
the multiplier from 1 to 2 is

    H_D = (q + q^(D−3))/(1 + q^(D−2)).

This fixes the solution at every removed layer. It also
gives the inverse reconstruction from the first value.
A source antisymmetric across the plate is invisible to
this comparison. No reconstruction of that sector follows.

Let P copy merged central potentials to their vertices,
G the ordinary triangular Laplacian, U the diagonal of
open vertical positions and T the Fourier multiplier H_D
or q. With a the central potential and b the adjacent
one on either side, the two equations are

    Pᵀ[GPa + 2U(Pa−b)] + v A₀ a = r
    Gb + b − U(Pa−b) − T b + v A₁ b = 0

where A₀ = Pᵀ(I+U/3)P and A₁ = (7I+U)/6. Multiplying
the second equation by two counts both sides in the
energy. Positive v gives a unique solve by positivity
of the original form. The observer response is rᵀa.

## Generate the records in order

Set v = 9(1−z)²/z with z the generating variable for
local field writes. Then

    q = z / [12 + (g−22)z + 12z² − z q].

The zero constant term determines the whole series.
The [reader](memory.py) uses convolution and series
division. At lag k the coefficient is a polynomial in
G of degree at most k−1 by induction. Hence only
previous records within that horizontal range enter.
The implementation uses a Fourier transform to apply
the same polynomials.

Let p₀ = 0, p₁ = A⁻¹r and

    pₜ₊₁ = 2pₜ − pₜ₋₁ − A⁻¹ Lpₜ/9.
    y₀ = ‖j‖²,   yₜ−yₜ₋₁ = −rᵀpₜ/9.

The first line sums to p(z) = 9(L+vA)⁻¹r.
The second is the [electric recurrence](../HELD.md)
on the driven links. The computation therefore keeps
only the central value, the adjacent value and its
history. At depth 32 the largest absolute difference
from the full 32³ computation through 110 writes is
below 10⁻¹² on the two by two matrix. Depths 4 and 9
test early return paths. The two-memory solve agrees
with the direct calculation of S(1/256) within 2 × 10⁻¹⁰.

Equality for all positive v fixes the positive spectral
measure by expansion at large v and polynomial
approximation on the bounded interval. The total weight
‖j‖² then fixes the static mass of the measure. Thus
the same calculation fixes the [Gaussian line test](LINE.md)
when the field preparation, energy and gate rule are
held fixed. This is a reconstruction of specified
comparisons. It provides no hardware for preparing the
quantum field or implementing all its observables.

## When can the holders tell the depths apart?

Write b_D and b_∞ for the adjacent components of p(z).
Subtract the two symmetric inverse matrices. Their only
changed block is the second diagonal. Hence

    rᵀ(p_D−p_∞)₀ = (2/9) b_Dᵀ (T_D−T_∞) b_∞.

Here the subscript 0 denotes the central layer.
The difference of multipliers is
q^(D−3)(1−q²)/(1+q^(D−2)). Its first term is
(z/12)^(D−3) times identity. If the first nonzero
adjacent impulse is bₛ, it is the same at both depths.
The first difference in y is at write 2s+D−3, with
coefficient −2‖bₛ‖²/(81 × 12^(D−3)). To find s,
evolve the central equation in rational arithmetic
until U P pₛ₋₁ is nonzero. Its twelfth part is bₛ.

| Gate | First difference for D = 32 | Size with sign | First resolved write |
| --- | ---: | ---: | ---: |
| Addition | 45 | −8.3652 × 10⁻⁴⁷ | 113 |
| Withdrawal | 43 | −1.4966 × 10⁻⁴⁵ | 110 |
| Joint | 43 | −1.4966 × 10⁻⁴⁵ | 108 |

The [independent volume recurrence](test_memory.py)
compares depths 32 and 40 through stop 45 modulo 65537.
The latter has no winding signal by then. The last column
compares the depth 32 return rounded to eight decimals
with the infinite-depth calculation at the same horizontal
period 32. Require separation above 2 × 10⁻⁸, allowing
10⁻⁸ per side. All three differences exceed .001 at
some stop through 180. Inferring D from the leading
coefficient requires the specified family and sufficient
precision. Other responses with the same boundary
transfer are tied.

## Why keep a depth coordinate?

For one fixed horizontal mode, put independent input
on the boundary of the uniform tail. With D−3 inner
sites the two equal end drives excite the odd sine
indices m between 1 and D−3. Indeed the eigenvectors
are sin(mπk/(D−2)) on k = 1 to D−3. Their endpoint
sum vanishes for even m and is twice the first
component for odd m. For D = 4 the single site receives
both drives. Each odd mode therefore contributes a
distinct pole with positive residue to H_D as a
function of v. The number of poles is ⌈(D−3)/2⌉.

A linear time invariant realization with h memory
coordinates per mode has a rational transfer in z with
at most h poles counting multiplicity, by the matrix
inverse formula. Each pole in v supplies distinct poles
under v = 9(1−z)²/z. Already the weaker bound of one
per odd mode excludes a uniform h. At infinite depth
q contains the square root of (g+4v/3)(g+4+4v/3).
For 0 < g ≤ 9 the two factors have distinct simple
zeros in z. Their product cannot be a rational square.

The depth description trades an increasing memory
for a fixed nearest-neighbour update at each position.
The bound concerns the complete uniform boundary
transfer per mode. It gives no uniqueness claim from
two gated impulses and no selection theorem for a
specific observer population.
