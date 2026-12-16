# How do the three measured currents enter one price?

[Observers and results](README.md) · [Generator and ports](law.py) ·
[Spectrum](spectrum.py) · [Checks](test_current.py)

## Three calibrated components

Use the registered positions x and weights w of the
[paired release](../README.md). At i let d point to a
neighbour j. Complete neighbourhoods give

    Σ w d dᵀ = c I,     c = 3π/32.

The calculation checks all directions against the same
16 slots. Supply a real oriented link phase Aᵢⱼ with
the opposite phase on reversal. A charged transfer i
to j receives exp(iAᵢⱼ). At each site form the directed
work differences on the two-component columns ψ,

    gᵢⱼ = √(w/2) (ψᵢ − exp(−iAᵢⱼ) ψⱼ).
    Qₐⱼ = √(w/c) dₐ,      Dₐψ = (Qg)ₐ.

Q has orthonormal rows. Set g = 0 on missing slots,
retaining all 16 outputs. As an alternative wall
preparation put ψⱼ = 0 there and book the second half
of that difference price separately at the inside end.
This gives a full w‖ψᵢ‖² on each missing direction in
the scalar bill. It needs no exterior position.

Keep the orthogonal residual g−QᵀQg at each site.
If the three projections are also kept separately the
total price is exactly the scalar kinetic energy plus
the [mean hold](../WORK.md), with the specified boundary
choice. This holds for complex columns and link phases.
The two-component space carries either the placements
or the [tag](CARRIER.md).

## Which operation can combine them?

Ask for a single output in the same complex dimension
as the input. Require a linear coherent combination
Σ uₐ Bₐ preserving the price ‖u‖²‖v‖² on every
real current direction u times an arbitrary input v.
This requirement concerns aligned components. Independent
complex currents can interfere. Polarization in u gives

    Bₐ†Bₐ = I,      Bₐ†Bᵦ + Bᵦ†Bₐ = 0   (a ≠ b).

One complex component would require three orthonormal
real directions in the plane. The [Gram identity](Current.lean)
excludes it. In dimension two, change the output basis
to make B₁ identity. The other two matrices are then
skew Hermitian, square to −I and anticommute. Diagonalize
the first. The second interchanges its +i and −i
eigenspaces, both of which must occur. A diagonal
change of phase fixes its remaining off-diagonal phase.
This determines the products Bₐ†Bᵦ up to a common input
basis. One realization before the output change uses
the three Pauli matrices. This proves minimal dimension
for the stated linear, equal-width rule. Keeping separate
records is an admissible competing law.

For this realization use the common record Σ σₐDₐψ.
Take the positive squared price of all detector records
as the generator H. For cyclic (a,b,c) in spatial order,

    H = I ⊗ H_scalar + Σ i σ_a ⊗ (D_b†D_c − D_c†D_b).

This identity follows by multiplying the Pauli matrices.
The code builds both operators independently. The
additional term can change the charge distribution
even with no applied circulation. The law acts during
the free interval, with the work meter disconnected.
It is an extra construction. No native v4 repair is
claimed to implement the combination or the coherent
adjustments of electric minima. Under a point phase
change χ the added link phases χⱼ−χᵢ conjugate H by
diag(exp(iχ)). The tests check this at nonzero flux.

A scalar part and three components perpendicular to
the input basis transform as ordinary scalar and vector
data under a proper reorientation of Q. In particular
the three measured differences have the spinor lift
on the input factor. For a common spatial turn by θ
about n, conjugation by cos(θ/2)I−i sin(θ/2)n·σ rotates
the Pauli triple by that turn, by direct multiplication.
This is covariance under changes of frame. An active
rotation of an irregular graph need not be a symmetry.
The independent experiment uses [circulations](ANGLES.md)
without commanding this lift.

## Why is the detected pair lowest?

At zero circulation the scalar part is real and the
commutators of real rows are real antisymmetric.
Consequently Θ(u,v) = (−v*,u*) commutes with H and
squares to −I. Every eigenvector has an orthogonal
partner. The proposed column and partner have common
Rayleigh quotient E and joint residual below 10⁻¹⁰.
A residual bounds the distance to the spectrum. To
count the possible low lines the audit uses a shift s
between the proposed pair and the next numerical line.
The shift is a numerical verification choice.

Permute H−sI symmetrically. Take a sparse numerical
factorization only as a proposal for a lower matrix L
and **real** diagonal D. Multiply LD L† back across
all rows in blocks. Let R be the residual against
the permuted operator. Let B be the largest row sum
of |L| |D| |L|ᵀ with entrywise absolute values.

| Missing directions | s | Negative D entries | B below | Maximum absolute residual row sum below |
| --- | ---: | ---: | ---: | ---: |
| Inactive | .162 | 2 | 660 | 10⁻¹¹ |
| Charged | .340 | 2 | 87 | 10⁻¹¹ |

On the orthogonal complement of the two columns with
negative weights the factor product is positive
semidefinite. The true third eigenvalue is therefore
at least s−‖R‖. This argument uses no condition number
or exactness of elimination. For scale, in ordinary
binary64 arithmetic without overflow or appreciable
underflow, each real or imaginary dot product uses
at most 23556 complex terms. Even allowing 32 elementary
roundings per term gives a relative product allowance
below 10⁻¹⁰ against the sum of absolute contributions
by expanding (1+2⁻⁵³)^(32 × 23556)−1. Allowing a
factor ten for complex components, row sums and the
subtraction gives 10⁻⁹(B+32) in addition to the reported
residual. This is below .000001 here. The test allows
B up to 2000 and residual up to 10⁻⁸, keeping the index
error below .000003. Either margin separates the pair
from the third eigenvalue.

The index calculation concerns the numerical matrix.
The two voltage reconstructions agree independently and
[bound the hold error](../WORK.md) by 1.50 × 10⁻⁸.
A diagonal error of that size shifts the spectrum by
at most the same amount. Use a further 10⁻⁸ on the
lower price for the numerical column. These are finite
numerical checks on the declared calibrated graph.
No interval verification of the full simulation or
uncertainty for an experimental gain is included.
