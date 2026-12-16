# What does the actual spherical carrier guarantee?

**At Level 202 the mean vacuum exponent per potential
link is below .136083 for every enrollment.** This is a
deterministic bound on the [held field gate](../HELD.md).
It does not select a particular observed link. There is
also a vacuum result for a fixed gate under independent
ballots on the infinite triangular tangent chart.

[Carrier](../../../../../../../../../../../executable_model/spherical_carrier.py) ·
[Area rule](../../../../../../../../../../reciprocal_seam/SPEC.md) ·
[Subdivision](sphere.py) · [Checks](test_surface.py)

## Closing links compresses the operator

Write F = 2^level. Before enrollment there are 10F²+2
vertices of the triangular sphere, 30F² undirected
edges and total area 10F². Each vertex receives degree
divided by six. Let A and L denote the resulting area
and graph Laplacian. If P copies a potential on each
merged face to its vertices, the two forms become

    Pᵀ A P,     Pᵀ L P.

An unenrolled link forces equal endpoint potentials.
Every link between distinct merged faces survives
with its multiplicity. A link within a face has zero
difference. Thus the merged spectrum is the restriction
of the original Rayleigh quotient to the face-constant
subspace. Constants give the one zero mode on both.
By minimizing the maximum quotient over subspaces of
each dimension, each ordered positive eigenvalue can
only increase. The upper bound nine follows by summing
the triangle identity

    (a−b)² + (b−c)² + (c−a)² = 3(a²+b²+c²) − (a+b+c)².

Each edge occurs twice and each vertex occurs six
times its area. The bound includes pentagons.

For a unit edge drive let Nₑ be its vacuum exponent.
Count absent edges as zero. Summing the diagonal
entries of the spectral function on seams gives
the trace on positive face modes, since the nonzero
squared singular values agree. With λᵢ the original
positive eigenvalues,

    Σₑ Nₑ ≤ Σᵢ 1/(2√(3λᵢ)).

Indeed each merged mode contributes
1/[4√(λ(1−λ/36))] and λ ≤ 9. This sum is over
potential gates. To average over enrolled gates alone
divide by their actual count. For a drive spanning
two gates use N(j) ≤ 2(N₁+N₂) by positivity.

## A bound independent of the enrollment

Pair the twenty triangles across the following base
edges in [carrier numbering](../../../../../../../../../../../executable_model/carrier.py).

    (0,1) (0,11) (7,10) (1,9) (7,8)
    (2,3) (4,11) (2,10) (4,9) (3,8)

Cut the ten rhombi apart and drop their diagonals.
Copy any original function to these ten square grids
of side F+1 vertices. Its unweighted square sum is
at least the original weighted one. Its edge energy
is at most twice the original because precisely the
cut boundary edges can be duplicated. The copy map
is injective. Minimax therefore bounds each ordered
sphere eigenvalue below by half the corresponding
disjoint-grid eigenvalue, counting zeros.

The grid eigenvalues are sums of 4 sin²(πa/(2F+2))
and the same term for b, with indices 0 to F.
Substitute the path vectors cos(πa(i+½)/(F+1))
at endpoints and inside to obtain this list.
On shell k = max(a,b) ≥ 1 each value is at least
4k²/(F+1)² by the chord bound on sine. There are
2k+1 entries per grid. Only nine positive sphere
modes are compared to extra zeros.

Every two sphere vertices are connected within 5F
links by going via base vertices. Thus the squared
range of a function is at most 5F times its energy.
Its area-weighted variance sum is at most 10F² times
one quarter of this squared range by comparison with
the midpoint. Using this for the first nine modes,

    Σᵢ 1/√λᵢ ≤ 9 √(50F³/4)
               + 10√2 (F+1)(2F+1+log F)/2.

Divide by 60√3 F² for the asserted mean. This gives
a size-independent constraint on how frequently the
vacuum line can be suppressed, including on correlated
enrollments. For example the fraction with Nₑ ≥ 1
at Level 202 is below .136083. Individual exceptional
links can have much larger exponents.

## What about a fixed measured gate?

Specify an additional completion law on the triangular
plane. Each endpoint independently accepts each link
with probability 15/16. An absent edge joins its two
vertices with probability q = 31/256. The probability
of an absent self-avoiding path of length n from a
fixed vertex is at most 6q(5q)^(n−1). Thus all merged
components are finite almost surely. Conditioning on
the 857 fixed signs in [the unfolding](README.md)
preserves this probability-one statement.

First take the unconditioned triangular torus of period
F in both directions. The positive eigenvalues of its
unmerged operator at centred integer modes a,b are at
least 16(a²+b²)/F² from the two axial differences.
The shell max(|a|,|b|) = k contains at most 8k modes.
Their inverse square roots sum over all shells to
at most F². By the same compression and trace proof,
translation and triangular symmetry imply

    E Nₑ ≤ 1/(6√3)

at any one potential edge. Couple growing periods to
the infinite plane on their interiors. Almost surely
each finite neighbourhood in the merged graph stabilizes,
since it touches only finitely many finite components.
Every local spectral moment converges, giving weak
convergence on [0,9]. The function equal to zero at
zero and 1/[4√(λ(1−λ/36))] elsewhere is nonnegative
and lower semicontinuous. Approximation from below
and Fatou's inequality transfer the expectation bound
to the limiting measure. The exponent is finite almost
surely for each of the two named gates and their sum.

The fixed pattern has positive probability. Finiteness
therefore survives conditioning on it. The numerical
expectation bound is unconditional. No independence
of the unobserved part of a particular archived seed
is asserted. This argument gives neither a thermal
bound nor convergence of individual finite vacuum
weights. The [flat extension](LINE.md) is a separate
deterministic completion.
