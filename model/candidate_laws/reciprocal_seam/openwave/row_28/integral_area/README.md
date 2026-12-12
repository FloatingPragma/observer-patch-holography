# Can a larger surface give the same loop readings?

**One transfer identifies the six sides and weight of a complete face.**
The calibrated inverse return on that rim then fixes the total weight
of any finite connected surface with ordinary pairwise differences.
The other weights can be arbitrary positive numbers. A second proof
uses integer windings and equal area units, even without knowing which
regions are wound. Neither proof assumes the total being sought.

The first test works on the Level 202 neighbourhood of observer 0.
On Level 2 we can do both tests. With a calibrated spectral range,
65 rounded rim sums distinguish 960 corner units from 951 and every
other integer count. These are simulations on the surveyed enrolments.
The physical interpretation requires a separate check below.

[Two comparisons](star.json) · [Reader](star.py) · [Rounded data](record.json) ·
[Filter](read.py) · [Integer proof](Integer.lean) · [Tests](test_area.py)

## Which surface does a winding probe?

Consider any finite connected difference instrument. Each oriented port
compares two distinct regions with coefficients +1 and −1. Allow parallel
ports and omit null rows. Write D for these differences, G for the
diagonal of positive region weights and K = D G⁻¹ Dᵀ. Use the calibrated
electric norm and the [c2 and c3 update](../../../SPEC.md#declared-construction).
Extra unobserved ports are allowed. A calibrated single transfer must
start the unit difference on its own port only, with zero magnetic
difference. This condition matters if a proposed physical realization
adds hidden channels.

Move one colour from observer 0 (1597151118) to 1597151119 with
[three held spectators](../light_area/collective/README.md) and compare
against parking. Divide by the signed initial transfer. Call its port k.
At the first free comparison pool 21 signed differences. At the second
only the launching pair needs to compare. With r₁ and r₂ the normalized
returns on k and X₁ the vector of first readings,

    Kⱼₖ = 9(δⱼₖ − X₁ⱼ),     (K²)ₖₖ = 81(r₂−1) + 27 Kₖₖ.

The two faces at release are complete locally. Even if a later pulse
leaves the surveyed neighbourhood, the second return only uses the
first reads on those two rims. The same experiment on Level 2 moves
a colour from 0 to 64. The replay verifies both Level 202 manifests
and the complete-sphere manifest, with hashes in the receipts.

| Level | r₁ | r₂ | Magnitudes in column k of K | Sum of squares and second moment |
|---|---:|---:|---|---:|
| 202 | 13/15 | 157/225 | 3 × 6/5, 3 × 1, 15 × 1/5 | 198/25 |
| 2 | 34/45 | 62/135 | 1 × 11/5, 5 × 1, 4 × 6/5 | 78/5 |

Since K is symmetric, the two sums agreeing exactly leaves no room
for a missing nonzero entry. In the control, suppressing any one
other response while keeping the second return fails the equality.
For ordinary incidence, the diagonal d is the sum of the two reciprocal
weights. An edge sharing both endpoints has magnitude d. One sharing
just one has the corresponding reciprocal weight. An unrelated edge
gives zero. Thus the two distinct intermediate magnitudes identify
both endpoints by weight, and the signs orient each incident port.
Include the parallel edges in both rims. Exactly one rim has six
ports in each experiment. Its reconstructed weight a is 1. On Level
202 this is the rim of loop 2, and on Level 2 it is loop 1. We compare
the labels with the chart only after reconstruction.

An [inverse electric return](../operational_endpoint/README.md) on
this rim x gives R = xᵀK⁺x. Solving Kz = x for the signed column of
this one region gives R = a − a²/B, where B is the total weight.
Thus **B = a²/(a−R)**. This identifies B even among surfaces with
unknown distant weights. The Level 2 exact reading R = 159/160
gives 160. At Level 202 the [finite chart identity](../reachable/boundary/README.md)
predicts R = 1 − 1/(10 × 4²⁰²) given the full declared construction.
The short trace does not resolve this deficit. The argument uses exact
means and a known step and source gain. In particular a small residual
in the moment test could hide a weak coupling.

The [larger surface preserving every old launch](../whole_screen/README.md)
has a port comparing a weighted average against an extra region.
That port is outside the pairwise class. The first column alone
cannot reject this extension without a reason to require pairwise
comparisons on the physical surface.

## A different proof from one scalar

Give each unit of measure weight 1/6 in the same calibration. One
region can hold many units. Let h be their unknown positive integer
total. Permit a completely unknown integer winding profile f, with
either sign and many turns. Only require the [variance identity](../whole_screen/README.md)
on that surface. In corner units J = 6R. Subtract from all heights
the nearest integer to their mean. If Y is their sum and Q their sum
of squares, then

    J = Q − Y²/h,    2|Y| ≤ h,    |Y| ≤ Q,    Y ≡ Q (mod 2).

Each occupied unit counts once. The last two facts follow from
|k| ≤ k² and k ≡ k² modulo 2 for integers. On a connected pairwise
instrument, integer port differences give integer heights up to a
common offset by summing along paths. For general difference
instruments the integer heights are an additional hypothesis.

Suppose 5 < J < 6. Then Q ≤ 2J < 12. For h > 49, Q ≥ 7 would give
J ≥ Q − Q²/h ≥ 7 − 49/h > 6. Hence Q = 6 and |Y| is 2, 4 or 6.
Small h can be checked by testing whether hJ is an integer.
If J = 6 − 36/W for positive integer W, then 36h = Y²W.
When 9 does not divide W only |Y| = 6 works, forcing h = W
and six unit heights of a single sign after the shift.
[IntegralArea.signed](Integer.lean) proves the scalar implication.
For W = 60 × 4ᴸ with L ≥ 2, the reduced denominator W/12 exceeds
49 and W is not divisible by nine. For a failure control take W = 990.
Six signed heights can then realize exactly the same J at h = 110,
440 and 990. An extension by a fractional mean also drops a hypothesis.

## A shorter measurement with rounding

We use a spectral calibration for this test only. For M = K/9, every
positive mode seen by the loop must lie in [1/25,4]. On the two Level
2 charts the shifted characteristic polynomial after dropping the zero
root has coefficients of one sign at 1/25 − t. This excludes all
smaller positive roots. The [corner bound](../reachable/boundary/age/README.md)
gives the upper bound 1 before the control. For the control a weight
on the largest face decreases by 3/2, less than half its original
weight. The positive quadratic form grows by at most a factor two.
An unknown extension with a slower mode needs its own calibration.

For a mode m let r₋₁ = r₀ = 1 and rₖ₊₁ = (2−m)rₖ − rₖ₋₁.
For Chebyshev polynomial Tₙ form the degree n−1 polynomial

    F(m) = [1 − Tₙ((101−50m)/99) / Tₙ(101/99)] / m.

The argument runs from 1 to −1 across the calibrated band. Therefore
|1−mF(m)| ≤ δ = 1/Tₙ(101/99). Expand F in the rₖ basis by the
recurrence. Each observed rim sum weights these polynomials by the
same nonnegative spectral intensities. There is no zero mode in x.
The weighted sum times 2/3 estimates J since M = K/9. Propagate half
a final decimal unit per reading with the absolute coefficient sum,
then divide the endpoints by 1+δ and 1−δ. This bounds rounding of
exact means. A finite shot experiment also needs its sampling errors.

| 65 rim sums at eight decimal places | Enclosing interval for J | Compatible h |
|---|---|---:|
| Registered Level 2 | 5.9624741 to 5.9625269 | 960 |
| Remove nine units from a different region | 5.9621191 to 5.9621719 | 951 |

The second row is a changed-weight control. The reader tests integers
between Y²/(6−J low) and Y²/(6−J high) for each possible |Y|.
The first 64 readings with this filter leave an ambiguity in at least
one trial. The same band is unproved at Level 202. For the predicted
Level 202 response increasing the total by one unit changes J by
only about 5.86 × 10⁻²⁴⁶. The exact implication there uses the
construction, without requiring this experimental precision.

## What would make the weight a cosmological measurement?

The first result removes a larger **intrinsic** area on the calibrated
pairwise instrument. It does not distinguish that surface from a shell
inside a larger horizon. The [shell theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L97-L135)
permits exactly that interpretation. Calling the ports pairwise in
the effective geometry, assigning one unit face the proper area
2P★ℓP² and identifying the whole comparison surface with this
observer’s vacuum horizon are substantive physical premises. With
them the [static implication](../static_cap/README.md) gives Λ.
A stationary clock comparison on a shell of independently surveyed
area one quarter of the nominated area tests that assignment.
The predicted squared clock ratio is 3/4, versus 15/16 for four
times the horizon area. The winding test alone cannot supply that ratio.

Run from the repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.integral_area
d=model/candidate_laws/reciprocal_seam/openwave/row_28/integral_area
python3 -B -m "$m.star" | diff - "$d/star.json"
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Integer.lean")
~~~
