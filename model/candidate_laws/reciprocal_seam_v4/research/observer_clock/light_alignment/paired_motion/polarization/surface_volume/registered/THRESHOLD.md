# Could either observer miss a lighter free charge?

**On the [registered refinement](README.md), the lowest
free addition and withdrawal frequencies both tend to the
observed line M.** This includes modes concentrated near
missing routes, even ones orthogonal to the prepared charge.
A fixed frequency below M eventually admits no such transfer.
The two receivers can still see different weights at the same
frequency. The result gives no count of species at threshold.

[Bound](threshold.py) · [Matrix checks](test_threshold.py) ·
[Rest response](CUTS.md) · [Neutral symbol](../matching/THEORY.md)

## 2a · A bound at every division

Use the releases, electric coefficient m, matched counts
n = L³ per comparison interval and two readers of the
[experiment](README.md#2a--what-do-the-readers-measure).
An addition probe can deposit a lower into an empty
positive seat. A withdrawal can empty a filled negative
seat. Here the probe resolves the free generator by its
frequency, with the same store subtraction as in the
[work comparison](WORK.md). A finite pulse can also
transfer off resonance. This bound concerns the spectrum,
without assuming that either home sees all its lines.

Let ψ be **any** normalized eigenvector of the full
H = n(D + m β P) with signed frequency λ. Write

    p = n ‖Pψ‖²,     t = n ⟨ψ,Rψ⟩,     R = (Q+Q†)/2

with R acting on both rails. Taking half the anticommutator
of H with β and with the rail swap X gives respectively

    m p = λ ⟨β⟩,        t = λ ⟨X⟩,        (m p)² + t² ≤ λ².

Indeed β and X anticommute and each squares to one.
The [mirror rule](../frames/MIRRORS.md) gives a positive
form for R, the sum of squared differences on all directed
attempts with coefficient w/4. The mass term counts every
paid anchor. Both statements include reflected attempts.

Group the n relative positions at each anchor into the
[three-digit box](CUTS.md). Scale the column by √n and
call the resulting values f(z), with z a digit triple.
The norm at a digit includes every anchor, frame, rail
and tag. Let a = f(0) and let b be the mean over the box.
Then ‖a‖² = p and the mean of ‖f‖² is one. All internal
edges along the three digits exist. Discarding all other
edges gives

    t ≥ Σᵢ Wᵢ Σ_{z,z+eᵢ in box} ‖f(z+eᵢ)−f(z)‖².

The conductances Wᵢ are half the measured weights for
(0,0,1), (−1,0,0) and (0,−1,−1). Changing frame just
permutes the underlying directions at fixed weight.

The path Laplacian on L consecutive points has orthonormal
modes 1/√L and √(2/L) cos(π k(j+½)/L), 1 ≤ k < L,
0 ≤ j < L. Substitution gives eigenvalues 4 sin²(π k/(2L)),
also at the two ends. Take products φₖ and call the weighted
sum of the three eigenvalues rₖ. For the zero digit
j = floor(L/2) on every axis. Define

    G = Σ_{k≠0} |φₖ(0)|²/rₖ,       B = 1/(n min_{k≠0} rₖ).

Set both to zero at L = 1. Expanding f−b in the nonconstant
modes and applying Cauchy–Schwarz gives

    ‖a−b‖ ≤ √(G t),       mean ‖f−b‖² ≤ B t.

Thus for c,s positive with c²+s² = 1,

    1 ≤ (√p + √(G t))² + B t
      ≤ [1/(c m) + (G+B)/s] (c m p + s t)
      ≤ [1/(c m) + (G+B)/s] |λ|.

Minimizing the bracket gives the lower bound
[(1/m)^(2/3)+(G+B)^(2/3)]^(−3/2), including the limit
at L = 1. In fact B ≤ 1/(4 L min W) and G ≤ 14/min W.
Use sin(π k/(2L)) ≥ k/L and |φₖ(0)|² ≤ 8/n. At most
7j² modes have maximum index j ≥ 1. With m = 1/36 the
uniform bound exceeds .00138 radians per comparison
interval. The computed bounds at L = 2, 3, 49 exceed
.01560, .01820, .01813 respectively. They need no limit
of the outer surface or its mirrors.

The checks compare the cosine sums with the real space
Laplacian and diagonalize both tags, both rails and all
eight frames on one box with all exterior exits reflected.
Removing the paid contact from that box restores an exact
zero mode. The test deliberately changes the cuts. The
inequality itself applies to the complete registration.

## Why the lower edge converges to the line

Consider any sequence with L increasing and |λ| bounded.
Then t and p are bounded, B tends to zero and ‖b‖² → 1.
The next step computes the disturbance at a paid contact
without assuming periodicity of the survey.

On an infinite digit lattice let D₀ be the neutral
translation operator in a fixed frame. It acts independently
in each box label after extension to the infinite lattice.
The change from digits to (h,l,r) is unimodular. The
[neutral symbol](../matching/THEORY.md) therefore has the
same torus averages in these variables. Let K(z) be the
matrix Fourier coefficients of D₀(θ)/s(θ)², using the
transform convention in which this is the convolution
kernel of the inverse. The value at θ = 0 is immaterial.
This inverse is square integrable since s is bounded below
by a constant times distance from zero in three dimensions.
For any finitely supported column h we have K ∗ D₀ h = h
by Fourier multiplication. No bounded inverse on all
square summable columns is required. Parity gives

    K(0) = J X,           J = mean R(θ)/s(θ)².

The same J works in every frame. In what follows the kernel
acts separately in each frame and identically across all
anchors. Its squared matrix norms have summable tails
uniformly over the eight frames, independent of how many
anchors there are.

Take a scalar cutoff η equal to one within maximum digit
distance L/8 of zero and zero beyond L/4, linear in between.
Extend h = η(f−b) by zero. Every stencil in and next to this
support stays in its own box for large L. There the actual
equation has only one paid site per box. Constants have zero
neutral transfer. Consequently

    D₀ h = −m δ₀ β a + (λ/n) η f + [D₀,η](f−b).

The middle term has norm at most |λ|/√n. The last term
is supported at distances at least L/8 minus the fixed
stencil range. Its norm is at most C ‖f−b‖/L, since each
edge difference of η is O(1/L) and the stencil is finite.
Here the norm sums over all digits and labels. It is
bounded after division by L since ‖f−b‖² ≤ n B t = O(L²).
Convolve with K and evaluate at any **fixed** digit z.
Cauchy–Schwarz bounds the middle contribution by a constant
times |λ|/√n. For the commutator only the receding tail of
K enters and its contribution tends to zero. This proves,
in norm over all labels together,

    f(z)−b = −m K(z) β a + o(1).

In particular b = (I + m J X β) a + o(1). Since X β is
skew adjoint and unitary, p → 1/(1+m²J²). This step
rules out a bounded frequency with vanishing total
contact weight, even for modes localized along a cut.

The contact also costs gradient energy. Retain all neutral
edges with both ends within a fixed digit radius. At large
L all are real and their contribution to t is nonnegative.
Replace f on these edges by the preceding expression.
The constant b cancels, leaving the energy of −m K β a
on that finite set up to o(1). On the full infinite lattice
the corresponding matrix form in each frame is

    Σ_z K(z)† (R K)(z)
      = mean [D₀(θ) R(θ) D₀(θ)/s(θ)⁴] = J I.

This is Parseval applied to the scalar symmetric transfer.
The finite edge sums increase to that matrix uniformly in
the finitely many frames. First send L to infinity at
fixed radius, then increase the radius. Since p is bounded,

    lim inf t ≥ m² J/(1+m²J²).
    lim inf |λ| ≥ √(m²+m⁴J²)/(1+m²J²) = M.

The [prepared column](CUTS.md) gives an eigenvalue within
its vanishing residual of a trial frequency tending to M.
Frame reversal gives the negative partner. This proves
convergence of both thresholds. It also shows why the
terminal price m alone gives the wrong answer.

## Which decay channels does this exclude?

On the filled **free** array an additional particle and
hole cost at least twice the smaller threshold. At fixed
net charge, three free excitations therefore cost at least
3M in the limit. No state in that sector lies below the
single line by a fixed positive amount. The proof does
not give a convergence rate for that last exclusion or
exclude families approaching the same line. A detector
with finite resolution needs the finite bounds. Radiation,
binding, continued driving and changes to the occupied
reference require their own energy and stability tests.
Neither matched clocks nor a particle species follow from
this argument.
