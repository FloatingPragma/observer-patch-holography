# How much energy lies inside the middle region?

**Three concentric readings bracket the energy inside the middle region when each contribution is nonnegative and the same calibrated kernel applies.** The bound allows part of the source to lie outside every measured region. For signed differences the two endpoints can reverse.

[Finite sum in Lean](Readings.lean) · [Exact controls](test_shell.py) · [Compact test](../row_19/regions.md) · [Rest-energy comparison](../rest_reference/stress.md)

## Conditional observer experiment

For the same preparation and matched clock event take regional readings on fresh copies. On a sphere let a be the surveyed angular radius from the same centre, 0 < a < π. Suppose one observer's reading S satisfies

    S(a) = K Σᵢ eᵢ max(cos θᵢ − cos a, 0) / sin a

for independently calibrated positive K, energy contributions eᵢ ≥ 0 and angles θᵢ. This assumes a particular weighting of the regional contributions. Showing that a given detector has this response, with the same source and normalization on each region, is a separate premise. The observer needs just the three readings and their calibrations to use the bound.

Set x = 1 − cos a, uᵢ = 1 − cos θᵢ, y(x) = S(a) sin a / K. Then y(x) = Σ eᵢ max(x−uᵢ,0). The [flat proper ball](../rest_reference/stress.md#can-a-local-slope-already-give-an-enclosed-energy) has the same algebra with x = R² and y = ℏc R S(R)/π.

For x₁ < x₂ < x₃ define L = (y₂−y₁)/(x₂−x₁), H = (y₃−y₂)/(x₃−x₂). Denote the energy at u ≤ x by E(x). Then

    E(x₁) ≤ L ≤ E(x₂) ≤ H ≤ E(x₃).

Each term at or inside the smaller boundary contributes its full energy to the secant. A term in the intervening shell contributes the fraction (x₂−u)/(x₂−x₁) for the first secant. A term at or beyond the larger boundary contributes zero. The [finite inequality](Readings.lean) sums these cases. Positive averaging over the same sample of times preserves the inequalities for the mean. A persistent mean does not imply a lower bound at every time.

## What three readings leave unresolved

Assume no independent information on total energy or further restrictions on allowed source positions. For 0 ≤ y₁/x₁ ≤ L ≤ H every candidate m between L and H is attainable as E(x₂). Put energies y₁/x₁, L−y₁/x₁, m−L and 2(H−m) at 0, x₁, x₂ and (x₂+x₃)/2 respectively. Substitution recovers all three readings. For example x = (1/4,1/2,3/4) and y = (0,0,1/4) allow anything from zero to one inside the middle **closed** region. The endpoints can be distinguished by a fourth measurement between the last two. This is a calibration example.

At fixed x, absolute errors εᵢ in y give a valid lower bound max(0,L−(ε₁+ε₂)/(x₂−x₁)) and upper bound H+(ε₂+ε₃)/(x₃−x₂). Propagate radius and common gain errors jointly before using them. A lower bound above the upper rejects the calibration or positivity. Even an exact result on positive contributions cannot be applied directly to the difference between two preparations. Bound each separately, then subtract intervals. Subtracting a term at 5/8 from one at zero gives L = 1 and H = 1/2 for the same radii above.

## When the source is compact

If all changes lie inside the innermost region, even signed changes give L = H. Write r = tan(a/2), E = Σ eᵢ and M = Σ eᵢ cos θᵢ. Substituting the half-angle identities gives

    S(a)/K = [(M+E)r + (M−E)/r]/2.

The [positive peak exclusion](Readings.lean) therefore applies to increasing angles without taking a flat limit. A failed compact test can reflect energy outside the first region.

Weigh the pulse on a matched blank as well as the body. Repeat after moving the preparation away from the original centre and compare the two centres on the same clock protocol. This separates energy fixed to a location from energy carried along with a candidate body. A calibrated energy response of a pulse alone supplies neither the first entropy variation of a proper region nor the [stationary area comparison](../GRAVITY.md#what-would-suffice-for-gravity). Both identifications matter for a gravitational inference.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_shell"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/Readings.lean)
~~~
