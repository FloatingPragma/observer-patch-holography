# Two free-fall range surveys can determine Λ

A [single spherical release](../../dynamic_trace/contrast/README.md) gives a different test of these same records. All matched combinations of the three centred returns fall below the minimum change ratio for radius or its five-thirds power on the nonnegative branch.

[Three independent responses outside the launch span](MOMENTS.md) explain the excess. The measured obstruction survives an error of 0.00025 per return under reciprocity. A structural bound covers matched linear returns on any complete registered chart under the same hypotheses.

Three nearby freely falling probes leave the same event as one central
free clock. **Six pairwise ranges at each of two readings suffice** on
the branch below. No horizon area, common orientation between surveys
or initial velocity calibration is required. A third survey tests the
prediction. The three released electric signals on Level 202 fail that
test even allowing any fixed positive metric on the receiver readings.

[Simulated measurements](record.json) · [Replay](read.py) ·
[Controls](test_gram.py) · [Round tube comparison](../README.md)

## The finite implication

Assume four-dimensional Einstein vacuum Ric = Λg with a fixed stress
reference. In a parallel orthonormal frame along the clock, the
[timelike deviation equation](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4609-L4619)
for the three infinitesimal separation columns X is

    X″ = M X,      tr M = −Ric(u,u) = Λ.

Here u is the unit clock velocity and M is the symmetric tidal
acceleration matrix. Require M constant in this frame along the tested
segment. Its three eigenvalues need not agree. T is light distance per
proper clock interval. Take X(0) = 0 and three independent relative
velocities. Use the infinitesimal limit of distances at equal central
proper time in the clock's local rest frame. For example, the dot product
of two separations is half the sum of their squared ranges to the clock
minus half their squared mutual distance. This gives Gⱼ = X(jT)ᵀX(jT).
Assume one common distance gain and no focal point after launch through
the last survey. A finite swarm would need a bound on the deviation
from this linear regime.

For an eigenvalue m put C(m) = cosh(T√m) if m ≥ 0, and cos(T√(−m))
otherwise. In the negative case absence of a focal point through 2T
requires T√(−m) < π/2. Solving each scalar equation from zero and
doubling the interval gives X(2T) = 2C(M) X(T). Hence the three
generalized eigenvalues s of (G₂,4G₁) are the squares of C(m). Both
the common distance gain and the arbitrary initial velocities cancel.

    Λ T² = Σ f(s),     f(s) = acosh²(√s) if s ≥ 1,  −acos²(√s) otherwise.

A second protocol starts with X(0) invertible and zero relative
velocity. In that case X(T) = C(M) X(0), so use (G₁,G₀) before the
first focus. A single epoch of the first protocol cannot recover M
because the initial velocities can reproduce any invertible X(T).

**Held survey.** Tripling the interval in the common-launch protocol
gives X(3T) = (4C(M)²−I)X(T). The measured matrices must obey

    G₃ = (G₂−G₁) G₁⁻¹ (G₂−G₁).

The [controls](test_gram.py) mix and reverse the initial velocities.
Take T/R = log 2. De Sitter gives three factors 25/16. The product
dS₂(R) × S²(R) with the clock fixed on the sphere gives 25/16, 1, 1.
The same round area permits Λ = 3/R² or 1/R², distinguished here.
Flat space gives three ones. In flat space a cloud already separated
at time zero with X(jT) = (1+j)I/2 mimics negative curvature at the
first two surveys. Its third Gram matrix is 4I against 25I/16 predicted.

## Testing the Level 202 signals

Reuse [three supported turns](../../redistribution/local/README.md)
on the [joined survey](../../moving_surface/README.md) at observer 0
(1597151118). Release `20261203-electric-seams-v1`, both manifest hashes
and the digest of the 3,768 port reports are in the receipt. On matched
copies wind once on each of faces 1, 2 and 5 separately, restoring all
stocks. Each group records the oriented rim sum against parking divided
by three. The three columns of Yⱼ give those normalized responses at
comparison j. The replay checks both the staggered free step and an
independent recurrence. Launch and receiver rims lie at depth at most
one, well inside the depth-12 survey for the three comparisons.

Test the increments Dⱼ = Yⱼ−Yⱼ₋₁ as separation columns, allowing
Gⱼ = Dⱼᵀ H Dⱼ for **any fixed positive definite** H. The opening
increment is zero from the resting field preparation Y₋₁ = Y₀.
This is a proposed interpretation of signed means on different copies.
Independent mixtures of the three launches act by simultaneous
congruence. Require equal proper gaps in this interpretation and no
focal point through 3T.

Write A = D₂ D₁⁻¹ and B = D₃ D₁⁻¹. The eigenvalues of A are real
and above one in the tested data. No focus through 3T implies
C(m) > 1/2, hence G₂−G₁ positive definite. Two consequences follow.

* The volume ratio |det A| = ∏ 2C(m) is **2.16166**, below 9/4.
  That alone excludes Λ ≥ 0 on these premises. If one m is nonnegative,
  its factor is at least two, so the other two are below 9/8. Thus
  their mT² are each below −π²/16. The first mT² is below 1/4 since
  cosh(1/2) > 9/8. The trace is negative in all cases.
* The third survey excludes the entire proposed branch. Its determinant
  requires |det B| ≤ det(A²−I). The measured value is **0.279686**
  against a ceiling of **0.257839**.

To prove the ceiling, change receiver coordinates to make H the
identity. This conjugates A and B. The held identity gives
|det B| = det(AᵀA−I), with AᵀA−I positive definite. Use an orthogonal
basis making A upper triangular, possible since its eigenvalues are
real. With first row (a,vᵀ) and remaining diagonal block L, the Schur
complement of a²−1 in AᵀA−I is

    LᵀL−I − vvᵀ/(a²−1).

This is positive definite and bounded by LᵀL−I. Multiplying the
determinant bound by a²−1 and iterating proves the claim.

Allow absolute error 10⁻⁵ on each entry of every Yⱼ. The replay
bounds determinants at every corner of the resulting entry boxes.
Multiaffinity suffices. The signs of det(D₂−tD₁) alternate at
1, 6/5, 27/20, 8/5. The volume ratio stays below 2.162 and

    |det D₃ det D₁| − det(D₂−D₁) det(D₂+D₁) > 466.

This excludes a specific displacement reader. It supplies no negative
vacuum measurement. The physical probe, clock and tidal assumptions
remain open. On the [Level 202 prediction](../../static_cap/README.md)
a single Planck interval in de Sitter gives s−1 ≈ 9.32 × 10⁻¹²³,
far below the scale of this detector test.

Run from the repository root

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.normal_plane.gram.read
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/normal_plane/gram
~~~
