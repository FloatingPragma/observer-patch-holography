# What does a turn cost?

The [normal light comparison](../../grain/README.md) gives distinct round trips for two interpretations that agree on all tangential actions in a uniform Maxwell layer.

**The turn costs exactly the sum of its two legs on all 30 comparisons.**
The two owners sharing a seam can therefore determine the shape and
the electric calibration of their triangles under a specified local
Maxwell interpretation. That argument needs only five single transfers
and six turns. It does not assume equilateral triangles. Dropping the
uniformity of the field through a triangle, ten owners together still
obtain a lower bound of **more than 2.25 square light ticks per owner**
for the harmonic mean on loops 15 and 16. The previous
[ten-path bound](../patch/README.md) was 2.12622 under different assumptions.

[Readings](record.json) · [Replay](read.py) · [Controls](test_turn.py)
· [Scalar checks](Turn.lean) · [Earlier magnetic comparison](../README.md)

## What the participants read

Use the release 20261203-electric-seams-v1 survey around observer 0,
1597151118. The receipt pins both Level 202 manifests and the port
survey by SHA-256. On the common seam between 1597150344 and 1597150392,
each owner can compare a move to either of its other two neighbours.
Include all turns at either owner and the separate legs. Extend that
comparison to every station of the two six-sided loops. The stations
overlap at the first two owners.

On each path exchange one colour on a clear track with three balancing
spectators. On copies prepared as in the [transfer comparison](../../../row_14/transfer_clock/README.md)
put the move just before or just after a free step. Recombine the arms,
repeat in reverse and take minus the sum of the two phases. This cancels
a common linear tilt. The continuing comparisons, declared action
unit and phase detector are supplied. These are predicted mean readings
from the registered step on the surveyed ports. The archive does not
contain the coherent trials.

| Paths | Number | Phase each way | Electric cost | Visibility at least |
|---|---:|---:|---:|---:|
| Single leg | 19 | −1/108 | 1/54 | 0.994668 |
| Turn | 30 | −1/54 | 1/27 | 0.989364 |

Two turns through 1597150344 also give +2/9 at untouched ports of
loops 15 and 16. Dividing the magnitude by the electric cost gives
magnetic coefficients 6 and 6. Doubling the respective weight gives
+1/9. These are separate electric probes on the same paths.

## What the phase difference isolates

Use a local Maxwell layer with the [same electric and magnetic normalizations](../README.md#from-the-same-actions-to-a-proper-area-bound).
T is the light distance for a common local proper step. Z is the same
positive coefficient for all ten owners and u = TZ. Assume the
increment in a triangle from unit outward transport at side i is a
vector field Fᵢ. Its contribution to the electric cost is u times
its integrated squared norm. Assume linear superposition, locality
and that the same responses apply to each preparation. In particular
the two outside endpoints of a turn contribute just as they did on
the separate legs. Use disjoint interiors. There must be no additional
mixed cost at the centre or across stations. Nonnegative costs assigned
separately to each leg can be allowed for the lower bound.

Write eᵢ for the direct cost on leg i and eᵢⱼ for the cost of the turn.
At the middle owner the latter uses Fᵢ−Fⱼ up to overall sign. Therefore

    u ⟨Fᵢ,Fⱼ⟩ = (eᵢ + eⱼ − eᵢⱼ)/2 = 0.

This is orthogonality of fields integrated over one owner. It is not
an assertion of three perpendicular directions on a surface.

Take each owner to cover a straight triangle in a local Euclidean
survey, of area A and centroid g. Assume unit outward flux on the
selected side and zero total flux on the others, with first moments
at side midpoints mᵢ, including zero moments on silent sides. Require
the signed source to have unit integral and first moment g. Integration
by parts against the two position coordinates then gives

    ∫ Fᵢ dA = mᵢ−g,       pᵢ = (mᵢ−g)/√A.

These moment conditions and this survey are physical hypotheses.
The bookings determine integrated seam flux. They give no independent
location inside an owner.

## Two owners suffice when the through fields are uniform

Suppose only the differences Fᵢ−Fⱼ are constant in each triangle.
For example, this holds for least squared norm among divergence-free
fields with the prescribed side totals and midpoint moments. The
mean is fixed, and the constant vector furnishing those fluxes
attains the integral lower bound. Such minimization is an extra
condition on the reading.

The sum of all three fields has zero integral. It is orthogonal to
every constant difference. Since the fields were pairwise orthogonal,
their three squared norms equal the same q. The two differences
F₁−F₃ and F₂−F₃ have Gram matrix with diagonal 2q and off-diagonal q.
By constancy this is the Gram matrix of the corresponding midpoint
differences divided by A. The midpoint triangle has area A/4, so the
determinant is 1/4. Thus 3q² = 1/4. All three sides have equal length.
Adjacent triangles share an edge, so their lengths agree.

If the two endpoint fields exhaust the shared leg's cost,
2qu = 1/54 fixes **u = √3/54**. With extra nonnegative leg cost this
is an upper bound. Write S₁ and S₂ for the physical areas of the
disjoint loop interiors on the same layer. Let H be the harmonic
mean of S₁/(2T²) and S₂/(2T²), using two owner equivalents per
six-corner face. Opposite unit magnetic fluxes on the two faces cost
12. The squared magnetic density bound gives

    12 ≥ (T/Z)(1/S₁ + 1/S₂) = 1/(u H),
    H ≥ 3√3/2 = 2.598076…

Equality requires saturation of both costs, including uniform magnetic
density inside each loop. This derives the earlier equilateral value
without assuming the triangle shape.

## Does this require one particular source?

On an equilateral triangle with opposite vertices vᵢ the simplest
affine response is Fᵢ(x)=(x−vᵢ)/(2A). It has a uniform source of total charge one and constant normal flux on every side. For side length l
the mean of |x−g|² is l²/12, by integrating the barycentric coordinates.
In units of 1/√3 the Gram entries from the means are 1/3 on the diagonal
and −1/6 off it. The common fluctuation (x−g)/(2A) contributes 1/12
to every entry. Hence the off-diagonal is −1/12. With matched triangles
and no extra leg cost this predicts **2.2 times** the cost of a single
leg through a turn. The observed ratio is **2**. Even allowing unequal
shapes throughout cannot repair this affine model, since the zero cross
readings themselves force equilateral triangles under the assumptions
above.

The measured zero requires twice that fluctuation energy. Here are
two distinct realizations at the same measured cost.

* Keep the charge uniform. Add the same interior circulation to each
  field. Rotate the gradient of a smooth compactly supported function
  by a right angle. This gives a field with zero divergence, zero mean,
  zero boundary flux and zero inner product with the affine fluctuation
  by integration by parts. Scale its energy to equal that fluctuation.
* Change the charge profile. Let ρ be the fraction of the way from
  g to the rim on each ray. Keep each constant mean field. Multiply
  the affine fluctuation by 1/max(s,ρ)², with 0 < s ≤ 1. This preserves
  the boundary field and, by threefold symmetry, the mean. Inside
  ρ < s the source density is 1/(A s²), and outside it vanishes since
  (x−g)·∇ρ = ρ. The field is continuous at the join. The energy ratio
  to the affine fluctuation is
  4∫₀¹ ρ³/max(s,ρ)⁴ dρ = 1+4 log(1/s).
  The measured ratio 2 selects **s = exp(−1/4)** within this family.

Both constructions realize the local electric Gram data. Neither
is selected as microscopic dynamics. A measurement resolving the
interior flux through a smaller concentric triangle would distinguish
them. The first has fraction s² of the source inside that triangle
and the second has the whole source.

## A bound without constant differences

Keep the moments and the local action comparison. At each triangle
set xᵢ = 54u ‖Fᵢ‖² > 0. The two endpoint shares of a leg sum to at most
one by its measured cost. Projecting the orthogonal fields onto
constant vectors gives, by Bessel's inequality,

    54u Σᵢ pᵢ pᵢᵀ / xᵢ ≤ I₂.

The three pᵢ sum to zero and |det(pᵢ,pⱼ)| = 1/6, by the three equal
parts of the midpoint triangle. Taking determinants gives

    (9u)² f(x) ≤ 1,      f(x) = 1/(x₁x₂) + 1/(x₂x₃) + 1/(x₃x₁).

If H ≤ 9/4, the magnetic inequality gives u ≥ 1/27, hence f ≤ 9 at
each of the ten stations. Increase shares up to the full budgets,
which only decreases f. Assign the whole external leg to its tested
end. Each term 1/(xy) is convex for positive x,y by its positive
definite Hessian. Average the shares at each of the following types,
also averaging over equivalent slots in a type. Jensen's inequality
preserves f ≤ 9. Every interior edge joins the indicated types in
the [measured graph](read.py), so the two directed averages on its
class sum to one.

| Type | Count | Averaged shares | Necessary inequality |
|---|---:|---|---|
| Common edge | 2 | 1/2, a, a | 4a+1 ≤ 9a² |
| Adjacent | 4 | 1−a, b, 1 | 2+b−a ≤ 9(1−a)b |
| Outer | 4 | 1−b, 1/2, 1 | 3 ≤ 7(1−b) |

The last two imply b ≤ 4/7 and a ≤ 18/29. The first fails even at
that upper endpoint and requires a ≥ (2+√13)/9. Thus **H > 9/4**.
Lean verifies the contradiction and the scalar two-owner implications.
The geometry, projections and convex averaging are proved here.

For a relative tolerance ε on each direct and through cost about
the printed values, each off-diagonal entry in units of 1/54 has
magnitude at most 2ε. The Gram matrix is bounded above by its diagonal
plus 4ε times the identity, by bounding each mixed product with two
squares. Use those enlarged diagonal entries for xᵢ in the projection
bound, which follows as well by projecting any linear combination.
Each edge budget is then at most 1+9ε. Divide by that budget before
averaging. Allowing an additional relative ε on the magnetic cost
gives H > 9/[4(1+9ε)(1+ε)], above 2.04 at one percent. No physical
accuracy of this size is claimed.

## What follows for OW-28

The [widest wave comparison](../patch/FILTER.md) on the same two loops
gives at most 1.61990705, below even the weaker bound under these
hypotheses. If each owner equivalent is assigned 1.6309682414 Planck
areas, the stronger bound requires a comparison shorter than 0.792315
Planck times. The same normalization appears in the
[long-wave calculation](../../absolute_calibration/README.md).
These measurements do not independently set that duration, identify
a common proper Maxwell layer, or identify the counted surface with the
[observers' vacuum horizon](../../static_cap/README.md). The two-loop
conclusion concerns this local area interpretation.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.action_area.turn
d=model/candidate_laws/reciprocal_seam/openwave/row_28/action_area/turn
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Turn.lean")
~~~

Use `--mounted` with the release observations directory to check both
survey copies during the replay.
