# How much of the static price survives isolation?

**The two measured columns have different prices
even in an infinite continuation.** The entry at
1597177413 costs between .000379 and .000614 more
than the entry at 1597177764 per agreed field write.
The completely enrolled control costs between
.0277075339964 and .0277075339967 at every owner.

[Finite observations](README.md) · [Certificate](isolate.py) ·
[Independent checks](test_energy.py)

## Which limit?

Repeat the [expanded signed pattern](../surface/PANELS.md)
vertically and keep a **single** copy of that pattern
in the horizontal plane. Enroll every other link. For
the isolated experiment take the complete doubly
infinite depth line. Define the static cost relative
to a conductor at infinity by expanding grounded
boxes in every direction. This is a different boundary
condition from a free top on eight layers.

On a fixed finite horizontal cross section of N
connected owners with a single grounded bottom,
the constant horizontal mode alone costs d/(12N)
at height d. Indeed each horizontal cut must carry
three units of flux, giving squared cost at least
9/N per layer by Cauchy. The four isolated owners
of the measured extension have N = 1. They cannot
support a finite isolated price with this construction.

For unit current at owner a, let Gₐ be the minimum
squared flow norm on the infinite product with zero
divergence elsewhere. Equivalently take the supremum
of twice the potential at a less its edge energy over
compact potentials. The grounded boxes increase to
this supremum by inclusion. To see the flow statement,
complete the square against any feasible flow. Conversely
a finite supremum bounds the point functional on the
closure of compact gradients by optimizing its scale.
Its representing vector is a flow with the required
divergence and squared norm equal to the supremum.
The single lower costs 9χGₐ = Gₐ/12. Its opposite
charge resides on the distant conductor.

On the horizontal owner graph put L = DDᵀ. Let B
insert one source at each of the two tested owners.
Vertical Fourier transformation gives the two-site
Green matrix

    G = ∫₀^π Bᵀ[L+4 sin²(k/2) I]⁻¹ B dk/π.

The diagonal entries are Gₐ. One can first add a
positive multiple of the identity and then decrease
it to zero. The variational supremum increases to
the same limit, since every compact test converges
and the additional cost is nonnegative. Off-diagonal
entries follow by polarization. Finiteness at the
tested sites follows from the flow below. This
procedure does not assume convergence for an isolated
horizontal owner.

## Angular integration with an error bound

Write u = tan(k/2) and v = 4u²/(1+u²). Let M(v)
be the two-site response in the integrand. On the
logarithmic grid u = exp(mh) form

    T = (2h/π) Σ_{m∈ℤ} u M(v)/(1+u²).

For each positive spectral value λ of L the exact
integral is 1/√(λ(λ+4)). To check the quadrature,
set ξ = log(λ/(λ+4))/2. In log u the integrand
divided by that exact integral is sech(log u−ξ)/π.
The Fourier transform of sech x is π/cosh(πω/2).
For example shift the integral of exp(−iωx)/cosh x
by iπ. The vertical sides vanish and the pole at iπ/2
gives (1+exp(πω)) times the original integral equal
to 2π exp(πω/2). Periodize on spacing h. Integrating
one period gives Fourier coefficients at 2πj/h,
absolutely summable by this formula. Thus the relative
error is bounded uniformly in ξ by

    ε = 4 exp(−π²/h)/(1−exp(−π²/h)).

This bound integrates against every positive spectral
measure, including each linear combination of sources.
Finiteness excludes an atom at λ = 0 for these sources.
For h = log 2 the error is below 3 × 10⁻⁶.
The [ball checks](test_energy.py) also enclose
2h/π between .4412712003 and .4412712004.

## Bound each exterior without guessing its potential

Cut horizontal squares of 48 or 96 rhombi per side.
Use both triangles in every rhombus. Drop crossing
edges for an upper bound on M(v). Set the outside
potential to zero for a lower bound. Keep the two
unit sources and their cross term throughout. Both
inequalities hold as quadratic forms by the same
variational principle.

For either finite matrix K = L_cut+vI a floating
solve proposes the two columns X, rounded to multiples
of 2⁻³¹. With r = B−KX the exact response lies between

    BᵀX + Xᵀr   and   BᵀX + Xᵀr + ‖r‖²_F I/v.

The difference from the lower matrix is rᵀK⁻¹r.
The [integer check](isolate.py) uses row absolute
sum at most six and a range check before applying
the integer stencil. It computes the scaled products
and residual squares in arbitrary precision. No
sparse solve tolerance enters the enclosure.

For small v there is a second upper bound. Reach
the up triangle at (17,0) from either source on
the enrolled graph without using edges internal
to the clear quadrant extending to increasing
coordinates. The [path check](isolate.py) bounds
both lengths by a common p. Send a unit current
along this path. Split the remaining flow uniformly
on each successive diagonal of up triangles in
the quadrant. From (i,j) relative to its corner,
go to the down triangle of the same rhombus and
split the onward current in proportions i+1 to j+1
toward increasing i and j. At distance k this maps
uniform weight 1/(k+1) to uniform weight 1/(k+2).

Use M = 2^max(0,−m) diagonals numbered 0 to M−1.
Drain 1/M of the original current at each diagonal,
equally over its up vertices, into shunts of conductance
v. The two sets of edges to the next diagonal cost at
most 2/(k+1) there. The drain costs 1/[vM²(k+1)],
at most 1/(k+1). The total cost bounds each response
by p+3(1+max(0,−m)). The tail above m = 16 uses 1/v
instead. Summing both geometric tails before the
factor 2h/π gives at most (p+3(16+3)+1/4) 2⁻¹⁶
per diagonal, also bounding the absolute difference
of the two omitted diagonal sums.

## Resolving a difference smaller than the absolute errors

Let U and D be the upper and lower finite response
matrices. For Y = M−D use the sum and difference
vectors s = (1,1), d = (1,−1). Then

    |Y₁₁−Y₂₂| = |sᵀYd| ≤ √[(sᵀYs)(dᵀYd)].

Bound both factors by U−D and the first also by
four times the individual flow cap. The code rounds
the square root upward. Sum at all retained m, add
the tail and include the quadrature errors on both
diagonals. This comparison shares the exterior and
does not subtract separately rounded cost intervals.

| Width | 1597177764 | 1597177413 | Second less first |
| --- | ---: | ---: | ---: |
| 48 | .028532–.035149 | .029029–.035642 | .000198–.000795 |
| 96 | .028635–.032003 | .029132–.032498 | .000379–.000614 |

Both rows enclose the same infinite problem. The
width is the extent of the variational test.

## Completely enrolled control

Set s = 3+v. The diagonal Fourier inverse of the
two-owner matrix is s divided by
s²−3−2[cos x+cos y+cos(x−y)]. At fixed x integrate
over y by shifting it by x/2 and substituting the
half-angle tangent. The resulting denominator is
√[(s²−3−2 cos x)²−16 cos²(x/2)].
Substitute t = tan(x/2) for the other angle and
use the [factorization](Charge.lean). The answer is

    M(v) = s/(s²−1) / AGM(a,b)
    a = √((s−3)(s+1))/(s−1)
    b = √((s+3)(s−1))/(s+1).

Indeed the remaining integral from zero to infinity
of 1/√[(t²+a²)(t²+b²)] equals π/(2 AGM(a,b)).
The change y = (t−ab/t)/2 gives half the same
integral on the whole line with parameters √(ab)
and (a+b)/2. Evenness restores the positive axis.
The two parameters converge monotonically from
opposite sides to the same value. At equality the
integral is elementary.

Use 12 such iterations at 192-bit ball precision,
h = (log 2)/2 and |m| ≤ 96. The low tail uses the
same quadrant with p = 0 and M = 2^|m|. The high
tail and quadrature bounds apply as above. The
[angular check](test_energy.py) also integrates both
horizontal bands directly. The uniform result fixes
an electrostatic contribution in this chosen model.
It gives no independent measurement of the kinetic
cost of a moving charge.
