# Can the recorded missing links change the exclusion?

**The lowest charged threshold also fails the recoil
test with the 222 missing links repeated in depth.**
Use the horizontal plane with one copy of the
[measured pattern](../surface/PANELS.md) and full
enrollment elsewhere. The [isolated prices](ISOLATE.md)
near the observed gates do change. The uniform trial
energy remains an upper bound on the infimum, since
a charge packet can be prepared arbitrarily far from
the finite horizontal defect.

[Uniform bound](BOUND.md) · [Graph checks](test_energy.py)

## What needs to converge?

Use the same joint generator, reference, lower and
matched counts as in the uniform test. Restrict the
lower to the infinite connected component. The
disconnected columns have infinite single-source cost.
The charge can move in depth and over all surviving
horizontal contacts. Translation by a layer is exact.
It suffices to show that at horizontal positions tending
to infinity both the electrostatic price and each
nearest-link vacuum overlap converge to the uniform
values. Local agreement of a fixed number of electric
writes alone would be insufficient because the
occupation integral is singular at low frequency.

For the price use the [vertical integral](ISOLATE.md).
At each fixed v > 0 the horizontal diagonal resolvent
converges by local agreement. Indeed each power of the
bounded Laplacian uses finitely many steps and
polynomials approximate the resolvent uniformly on
its spectral interval. Far from the defect a clear
quadrant starts at the source, up to a bounded initial
path. Rotate or reflect the regular fan and choose
the extending directions away from the finite box.
The same unit flow with M = ⌈1/√v⌉ diagonals for
0 < v ≤ 1 and one diagonal for v > 1 gives
O(1+|log v|) uniformly. This bound is integrable
in the depth angle. At any fixed source in the
infinite component a finite path suffices. Dominated
convergence proves the price assertion.

## No unaccounted horizontal modes

On the infinite plane the closed spans of the horizontal
gradients Dᵀ and face circulations Cᵀ are orthogonal
and exhaust the active edge space. To check the last
statement, let an ℓ² edge field have both zero owner
sum and zero face circulation. Every finite simple
cycle encloses a finite union of merged faces.
Summing their boundaries cancels internal edges.
The zero cycle integrals give a potential by path
integration. Its gradient has finite energy.

Clip the potential at ±M. The gradients converge in
ℓ² as M increases by dominated convergence. Multiply
each bounded potential by a radial cutoff equal to one
up to radius R, decreasing linearly in log radius to
zero at R². There are O(r) edges per unit annulus
and the cutoff differences are O(1/(r log R)).
The squared gradient sum of the cutoff is O(1/log R).
Consequently compact gradients approximate the original
field, which is orthogonal to them by zero owner sum.
It vanishes. The argument works separately on finite
components. This removes a potential zero-frequency
ambiguity in the horizontal decomposition.

## A uniform estimate for the actual dipoles

For an active horizontal edge e use either of the
two horizontal difference operators

    J = D,                  W = I,
    J = C,                  W = A.

Write μₑ for the spectral measure of JᵀW⁻¹J at e.
For 0 < t ≤ 1 put r = J e, p = (JJᵀ+tW)⁻¹r, and
R(t) = rᵀp. A collapsed face dipole gives zero
throughout. Otherwise p lies between its values
at the two ends of the dipole, with opposite weak
signs. This follows by the positive-mass maximum
principle, since p is square summable and the
equation is homogeneous elsewhere. The potential
drop is at most one by the direct unit edge.
In particular |p| ≤ 1 independently of e and t.

Extend the equation to the completely enrolled plane.

* For owners, restore every deleted edge. This adds
  to r a sum of at most 222 unit-edge dipoles with
  coefficients equal to the potential differences
  on the missing links. Each is bounded by one.
* For faces, copy p to all vertices of each merged
  face. Let p′ denote this lift. Apply the unmerged
  triangular Laplacian plus tI. The resulting source
  sums to r on every cluster since their areas add.
  Every entry is bounded by 13, using degree six
  and |p′| ≤ 1. Subtract the ordinary unit dipole
  across e. The residual is supported on the fixed
  nonsingleton clusters and sums to zero separately
  on each. Route it along a tree in each cluster.

The [tests](test_energy.py) check these lifts on both
named links. In both cases the homogeneous source is
a bounded sum of bounded adjacent differences. The
bound depends on the finite defect and is uniform
in the placement of e.

On the triangular lattice the transformed source is
O(|k|) at the origin since each dipole has that
bound regardless of its translation. On the honeycomb
the projection onto the acoustic band obeys the
same estimate. At zero its projector averages the
two entries, annihilating the summed dipole after
factoring out the common translation. The projector
varies smoothly there since the other band is separated
by six. The optical inverse is bounded. The acoustic
denominators are bounded below near zero by
c|k|²+t with c > 0, and away from zero by a constant.
Parseval therefore gives

    pᵀWp ≤ C₁ [1 + ∫₀¹ s³/(s²+t)² ds]
         ≤ C₂ (1+|log t|).

For faces the left side equals the squared norm
of the lifted potential. Differentiating R and
integrating the estimate gives, uniformly over links,

    μₑ((0,t]) ≤ 2[R(0)−R(t)] ≤ C₃ t (1+|log t|),

since R(t) = ∫ λ/(λ+t) dμₑ. This estimate concerns
the positive part of each measure.

## Transfer the oscillator bound

At a fixed horizontal edge the two positive measures
above give the horizontal wave projections. A face
eigenvalue λ has u = λ/9. An owner eigenvalue λ has
mixed projection δ/(λ+δ). At a vertical edge the
owner spectral measure on nodes contributes with
projection λ/(λ+δ). These statements follow by
resolving the two components of the [side turn](FIELD.md).

Both occupation functions are bounded by a constant
times (λ+δ)⁻¹ᐟ² by the [uniform calculation](BOUND.md).
Integration in the depth angle gives at most
C(1+|log λ|) for horizontal projections since δ is
quadratic near zero. The dyadic sum of the preceding
dipole bound times this logarithm tends uniformly
to zero on shrinking positive intervals. For a vertical
edge the extra factor λ/(λ+δ) gives a bounded integral
by substituting k = √λ y near zero.

All three spectral measures converge weakly for links
tending to infinity by the polynomial argument.
For horizontal links cut off the integrand continuously
near zero, use weak convergence, then remove the cutoff
using the uniform estimate. For vertical links the
possible discontinuity at zero has zero limiting mass,
since the uniform horizontal owner graph has no square
summable constant mode. Thus every required vacuum
overlap converges. The same estimates give finite
occupations at each fixed active link.

## Compare the two energy tests

Use only the vertical momentum decomposition in
[the variational argument](BOUND.md). In its zero
fibre take the vacuum and a normalized constant
charge amplitude on horizontal squares of increasing
side whose distance from the defect also increases.
The omitted neighbours contribute at most a constant
times the perimeter divided by area. The remaining
trial expectations converge to the uniform expectation.
Hence E(0) < .176 on this irregular product as well.
Only the vertical hops depend on vertical momentum
and their displacement operators are unitary.
The same symmetric difference bound requires
E(0) ≥ 4/(3π) for the stated massive relation.

For the equilibrium exchange, removing horizontal
edges cannot decrease the point Green function by
the variational principle. Its kinetic form is
nonnegative. The same distant trials therefore
give equality of its zero-momentum infimum and
the uniform electrostatic price. Neither argument
proves an observable line for a gate localized
near the defect. They test the lowest sector on
the entire specified continuation. A different
large-scale pattern or a separate trapped species
requires a separate comparison.
