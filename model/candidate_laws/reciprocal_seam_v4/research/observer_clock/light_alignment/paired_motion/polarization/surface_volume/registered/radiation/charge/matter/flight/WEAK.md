# Why do short rings nearly agree?

**At each fixed volume the product of rest work and excess
curvature tends to c² as the electric price tends to zero.**
A contribution to its first correction vanishes identically
on depth rings. It grows logarithmically with side on cubes.
The correction reverses sign when lateral motion is allowed
in the [shortest test](BINARY.md).

[Weak-price calculation](weak.py) · [Trace identities](test_weak.py) ·
[Scalar checks](Flight.lean) · [Finite-price measurement](DRIVE.md)

## Order of limits

Keep the [periodic current](../PLANE.md) and its uniform
return rule. Let N be the number of cells, c = √(2/3),
κ the electric coefficient and W(u) the addition or
withdrawal cost with phase u per vertical step. Define

    P(κ) = W(0) W″(0)
    gₚ = G(p)/N
    μ = Σ gₚ bₚ₄
    ℓ = Σ gₚ ∂_z bₚ₃
    D = Σ gₚ² bₚ₄²/εₚ.

All sums here omit momentum zero. The derivative acts
on the third component of the unit current at fixed
horizontal pitch. The result at fixed finite volume is

    P(κ) = c² + κ [c(μ+2ℓ) − c²D/μ] + O(κ²).

Use at least two depth layers. The even term gives μ > 0.
The derivation does not bound the remainder uniformly
in volume. It does not extrapolate a finite-price theory
from a vanishing-price limit.

## Resolve the free degeneracy first

Put u = κs. Choose the Fourier sign giving argument z+u.
At fixed s near zero, rotate the nonzero orbitals into
their free driven bands. Their free gap stays positive.
In the free lowest subspace the filled nonzero energy
is common to the three number sectors. The compression
of the electric work has a scalar part and a zero-slot
matrix κ Σ gₚ b(p+u) · Γ, by the [occupation
calculation](../PLANE.md). In this formula the shift is
only in z. It changes no momentum transfer in G.

At first order the zero-slot matrix including the free
drive is κ(μβ+csΓ₃). Put

    w = √(μ²+c²s²)     X = μ/w     Y = cs/w.

The neutral determinant fills the two negative slots.
Adding the positive spin-up slot or emptying a negative
one costs κw. At fixed s the next trial level is
separated at first order. Inversion followed by spin
time reversal fixes the drive and preserves each odd
doublet. Particle-hole conjugation relates opposite
charges while reversing u. Inversion reverses u again.
The effective correction in each lowest doublet is
scalar by the antiunitary symmetry.

For precision about differentiation, eliminate the
gapped complementary block by its inverse near the free
energy. Subtract the common scalar and divide by κ.
The finite matrix on the zero slots is analytic near
(κ,s) = (0,0), including the scaled spectral parameter.
Its leading isolated eigenvalue has fixed multiplicity.
Equivalently take the trace of the isolated spectral
group after analytic finite-dimensional block reduction
and divide by its multiplicity. This gives a Taylor
expansion with two s derivatives on a smaller neighbourhood.
The actual ground choice uses κ approaching zero from above.

## Second order in the work

The free even term at zero contributes cs²X/2.
Differentiating the filled projectors contributes ℓsY.
The change of the horizontal components and the even
component of the exchange sum vanishes by depth reflection.
For the remaining contribution let V be electric work
at unit price, F the free energy above the filled minimum,
and Q the complement of the full zero shell. Set

    J(R) = ⟨V Q (QFQ)⁻¹ Q V⟩

on a determinant with zero-slot projector R and the
undriven nonzero sea. This is the second-order correction
subtracted by elimination. In this term changing the
nonzero bands or the energy denominator at order κ
would only affect third order.

Write R = (I−Xβ−YΓ₃)/2 and U for spin up on both rails.
The two charged projectors are R₋ = R(I−U) and R₊ = R₋+U.
Use their average minus the neutral term. Only terms even
in Y contribute since the measured work is even in u.
The resulting difference has the form A+B X+C X².
To see the degree, a single replacement depends at most
linearly on R before squaring, except for zero-to-zero
changes that remain in the compression. A double
replacement has at most two zero slots, since each
transfer is nonzero. After summing overlaps the occupation
or vacancy projector enters once per such slot.

Thus

    W(κs) = κw + κ²[cs²X/2 + ℓsY − A − B X − C X²] + O(κ³).

Use two derivatives in s and divide by κ² to get W″.
At s = 0 the term in B cancels out of P. The remaining
coefficient is c(μ+2ℓ) + c²(C−A)/μ. A constant error
in the assigned resting term would miss this cancellation.

## Which virtual transitions survive?

Here is an explicit evaluation of C−A. On any polynomial
of degree at most two in X,Y take the even average on
the β axis (X = ±1) minus twice the even average on
the Γ₃ axis (Y = ±1). On A+B X+C X² this gives C−A.
Apply this operation after taking the charged average
minus neutral. Any term affine in R drops out. Indeed
the constant cancels and the charge difference of R
is (I/2−R)U, linear in X,Y with no constant part.

For each nonzero momentum p write M = bₚ · Γ,
Q₊ = (I+M)/2, P₋ = I−Q₊, and use primes for −p
by conjugation with β. Put H = I−R, S = 2R−I.
The terms needed up to affine additions are the following,
each multiplied by gₚ²/(2εₚ).

| Replacement | Spin trace |
| --- | --- |
| One orbital at p | tr(P₋ S Q₊ S) |
| Two filled zero slots into p and −p | 2[tr(Q₊R) tr(Q₊′R) − tr(Q₊R Q₊′R)] |
| Two occupied nonzero modes into zero | 2[tr(P₋H) tr(P₋′H) − tr(P₋H P₋′H)] |
| One zero slot at each end | 4 tr(Q₊R) tr(P₋H) |

For a single change use the zero contraction −gₚ S.
For a pair leaving zero, antisymmetrize the two amplitudes
with coefficient 2gₚ. The two direct squares and their
cross term give the two traces in the second row after
dividing the ordered sum by four. Interchanging occupied
and empty gives the third. For the last row one ordering
has zero momentum transfer and vanishes. The other
ordering has amplitude 2gₚ. These counts also cover
p = −p modulo the reciprocal lattice. Pauli-forbidden
repetitions vanish in the antisymmetric expression.

For a check put b = (b₁,b₂,b₃,b₄) and h = b₁²+b₂².
Applying the axis operation to the four rows after charge
subtraction gives, in order,

    h − b₃² + 2b₄²
    −1/2 − h/2 − 5b₃²/2 − b₄²/2
    −1/2 − h/2 − 5b₃²/2 − b₄²/2
    1 + 6b₃² − 3b₄².

Their sum is −2b₄². The [matrix check](test_weak.py)
verifies the sum as a polynomial of degree at most two
by its values at zero, both signs of all four unit
vectors and all six pair sums. These determine the
constant, linear, square and mixed coefficients.
Consequently C−A = −D, proving the displayed formula.

## Why shape changes the answer

Use u₁,u₂,r for the horizontal currents and even term
in [the construction](../PLANE.md). Direct differentiation
and the [scalar identity](Flight.lean) give

    b₄ + 2∂_z b₃ = r/ε + c(1+cos z)(u₁²+u₂²+r²)/ε³.

On a depth ring the right side is zero at every nonzero
pitch. The first correction is strictly negative. On
cubes the lateral term is positive. Both terms must be
evaluated before drawing a conclusion about their sum.

| Shape | c(μ+2ℓ) | c²D/μ | First correction coefficient |
| --- | ---: | ---: | ---: |
| 1 × 1 × 3 | 0 | .030241 | −.030241 |
| 1 × 1 × 4 | 0 | .027914 | −.027914 |
| 3³ | .305034 | .005964 | .299071 |
| 4³ | .318914 | .002946 | .315967 |
| 5³ | .331206 | .001716 | .329490 |
| 8³ | .365375 | .000540 | .364835 |
| 16³ | .427375 | .000091 | .427283 |

The [full ring solve](weak.py) evaluates (P−2/3)/κ at
1/16 and 1/32 of the original price. At depth three it
gives −.030253 and −.030247. At depth four it gives
−.027933 and −.027924. The [shortest boxes](BINARY.md)
test the reversed sign at full price.

For cubes of side L the first column grows as Θ(log L).
Near the origin ε is comparable to |p| and G to |p|⁻².
The weighted integrand is O(|p|⁻³). On a fixed cone where
the horizontal pitch is comparable to |p| it is bounded
below by a positive multiple of |p|⁻³. Each small dyadic
annulus with radii above a constant times 1/L has a
number of grid points in that cone comparable to its
volume times L³. This follows by inscribing a box of
fixed relative width. Its contribution to the mean is
bounded above and below by positive constants. There
are order log L such annuli, and the rest contributes
a bounded amount. Similarly G²b₄²/ε is O(|p|⁻³).
The extra factor 1/N therefore gives D = O(log L/N).
The [positive limiting μ](../PLANE.md) keeps the
denominator bounded away from zero.

This is a nonuniform derivative at zero price. It gives
no divergence theorem at fixed nonzero price. In particular
the cost of adding a charge and the curvature of that
cost cannot be identified in a large sample by exchanging
the order of these limits.
