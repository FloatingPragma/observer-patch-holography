# Can two local entropy tests suffice for the whole region?

**The two entropy gains together bound the three-holder gain from above** for every stationary mixture uniform in the three admitted branches. One outside holder can measure the difference. The remaining geometric test compares the change of the whole boundary area to the sum of the two regional changes. This is a conditional reduction of [G4](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L292). Neither the regional volume nor any area is measured here.

[Calculation](patch_balance.py) · [Receipt](patch_balance.json) · [Checks](test_patch_balance.py) · [Finite sign and curvature](finite_surplus.md) · [One calibration for both pairs](prompt_balance.md)

## One holder, two delays

Use the [Level 1 release and calibrated reference](patch_charge.md#what-is-measured) on 0–16–12. A visits 16–12, B visits 0–16. These are simulated follow-ups with a supplied preparation on the 26 admitted channels and a colour reader. The receipt includes the archive and manifest hashes. For each delay compare 0's colour at launch and at the chosen count on a fresh copy. Include waits in the count and all outcomes in the denominator. These copies interact with the region and the launch reading disturbs them.

From the [outside repeat rates](patch_exterior.md#keep-the-pair-reading-hidden) R₂ and R₄ infer the common pair odd probability p and branch weights w,

    r = 1/√7,    a,b = (1∓r)/2,
    p = 3 − 4R₂,    m = (49 + 30p − 80R₄)/39,
    w = (1−m, (bm−p)/r, (p−am)/r).

Hold R₆ and the inner pair readings out. On separate undisturbed copies the two complete pair tables each have six probabilities (1−p)/6 and three p/3 by colour symmetry. Each visit preserves its own sign and each sweep returns the mixture. The whole register resolves branches and their multiplicities (10,8,8). The shared holder's marginal stays uniform. Let Δ denote changes from the selected reference. Report all entropies in nats.

| Preparation | R₂ | R₄ | R₆ | ΔH per pair | ΔH whole | Sum of pair gains less whole |
|---|---:|---:|---:|---:|---:|---:|
| Reference | .694031 | .459845 | .453130 | 0 | 0 | 0 |
| Uniform | .673077 | .427885 | .448317 | .027375 | .044944 | .009805 |
| Same adjacent tables | .673077 | .501943 | .557981 | .027375 | −.210334 | .265084 |

These are the [two finite interventions](finite_surplus.md#two-readings). They coincide on **both separate neighbouring marginals at every age**. A history at just one end resolves the difference. With absolute errors .0001 on each unrounded R₂ and R₄ including those at reference, the last column lies within (.0097,.0100) and (.262,.268) respectively. These numerical resolution targets use affine inversion. To bound twice pair entropy minus whole entropy below, replace the subtracted entropy by its supporting plane at the centre. The resulting concave function takes a minimum at a box corner. For an upper bound replace the pair entropy by its plane and maximize the convex expression on corners. The inversion presumes the stated symmetry, stationarity and exclusion of the alternating channel.

## Why the bound holds at finite amplitude

Write the [reference](patch_charge.md#a-precise-consistency-test) as w₀ = (10,8 B^(−1+r),8 B^(−1−r))/Z, with B = exp(s) > 1. Its mean of Q = (0,a,b) is p₀ = 1/(1+2B). Write D for relative entropy and d(p∥p₀) for the binary version. Subtracting the modular variations gives

    ΔH_pair = s(p−p₀) − d(p∥p₀),
    ΔH_whole = 2s(p−p₀) − D(w∥w₀).

The key inequality is D(w∥w₀) ≥ 2d(p∥p₀). For t > 0 compare two reference moments,

    F(t) = (1−p₀+p₀ B t)² − [10 + 8 t^(1−r) + 8 t^(1+r)]/Z.

The second term is the reference mean of (Bt)^(2Q). The function and its first derivative vanish at t = 1/B. Its third derivative has the sign of t^r−t^(−r), so

    F″(t) ≥ F″(1) = 2 B² p₀² − 16/(7Z) > 0.

Indeed Z ≥ 10+16/B by the arithmetic–geometric mean inequality. After multiplying by 7Z/(2p₀²) the lower estimate is 38 B² + 80 B − 8. Hence for x = Bt the reference moment is at most (1−p₀+p₀ x)². Nonnegative relative entropy to the normalized weights w₀ x^(2Q) gives

    D(w∥w₀) ≥ 2p ln x − 2 ln(1−p₀+p₀ x).

Take x = p(1−p₀)/(p₀(1−p)), by limit at p = 0. This proves the claim. The difference G = D(w∥w₀) − 2d(p∥p₀) is strictly positive away from the reference, including changes invisible to the two pair tables. The proof uses the selected reference and branch values, with no small-change expansion.

## Retain the age and colour records

For **any** supported input, even with coherent alternatives, choose counts 0,2,4,6 with probabilities (4,3,3,4)/14 independently of the preparation. Use each pair on separate copies, retaining the count and all nine results in a sign-resolving basis. Conditional on that count let the pair entropy be averaged to give Hᵢ. The [clock identity](../consensus/timed_entropy.md#match-the-first-and-second-variations) gives each pair the same mean odd probability p = ⟨Q⟩. The joint 26-channel measurement in a basis refining Q gives the same mean. For this extension measure the branch totals directly or reconstruct them with a calibrated joint reader. Two exterior repeats alone no longer establish them.

Let Jᵢ be the entropy of the ideal nine-channel table with common p and uniform labels within each sign **minus** Hᵢ. This observable is nonnegative by concavity and the maximum entropy of uniform labels. It vanishes at the reference. Nonuniform probabilities within a whole branch can only lower the whole entropy at fixed w. Therefore

    ΔH_whole ≤ ΔH_A + ΔH_B + J_A + J_B − G.

The correction is necessary. Let X be A's odd projector at launch. Add (X−Q)/(128√(3/14)) to the reference density operator on test copies. This positive preparation changes only off-diagonal blocks between different branches. All whole-register probabilities are unchanged, yet the pair entropies decrease by .005089 and .005560 nats with ages retained. Both losses are measured by Jᵢ. The [test](test_patch_balance.py) verifies the zero blocks and the two complete pair entropies. On differentiable two-sided supported paths each Jᵢ, G and the within-branch entropy loss have zero first derivative at this reference. This gives equality of the first variations with the age retained.

## One remaining area comparison, conditional on the two local tests

Suppose each regional volume stays fixed along the comparison, the same independently calibrated η > 0 applies throughout, and those measured registers are the appropriate bulk entropies. Denote proper areas by Aᵢ. Suppose the **two local physical** ceilings give ΔHᵢ + ηΔAᵢ ≤ εᵢ. A sufficient single additional comparison is then

    η(ΔA_whole − ΔA_A − ΔA_B) ≤ G − J_A − J_B.

Adding gives ΔH_whole + ηΔA_whole ≤ ε_A + ε_B. Include any error in the area comparison on the right as well. For the stationary family even zero excess area suffices. The uniform preparation permits a positive excess up to .0097 nats at the stated resolution. On two-sided fixed-volume paths, exact local stationarity needs only equality of the whole area derivative to the sum of the pair area derivatives to give [whole stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40).

This is a test of changes across matched regions. There is no assumption that geometric areas add under a union or that each register already describes a proper ball. Overlap, centre and apparatus contributions must be included in the measured areas and entropy convention or bounded separately. The [exterior likelihood](patch_exterior.md) gives an information weight. Identifying it with ordinary calibrated physical area is still open. The sign test for curvature also needs the reference geometry and the error margins of [the finite comparison](finite_surplus.md#what-is-sufficient-to-force-curvature).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.patch_balance"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_patch_balance"
~~~
