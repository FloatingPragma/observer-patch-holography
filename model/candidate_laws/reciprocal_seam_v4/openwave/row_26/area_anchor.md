# Can one exchange calibration cover both pairs and triples?

**A coefficient fixed by the measured exchange gives all fifteen pair changes. It predicts only half of every triple change.** This rules out one proposed way to turn colour edge entropy into proper area, even with unknown geometry and unknown gravitational strength.

[Calculation](area_anchor.py) · [Exact checks](test_area_anchor.py) · [Two comparisons](area_anchor.json) · [Independent surface calibration](shell_scale.md)

## 2a · What the holders can read

Use the [six-holder guide](three_balance.md) of release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. In order, 288, 291, 290, 481, 483 and 480 are 0…5. Keep the same parked charges, exterior and A then B order. Use supplied singlet launches, with fresh copies at a common stop on their continuing records, including waits. All six record terminal colours in the same basis. Include every trial. These are simulations on the registered chart.

Let eᵢⱼ be the frequency of equal colours. On a triple T let R be the frequency of any repetition. Each colour occurs twice, so R is the sum of the three internal eᵢⱼ. The [pair](pair_balance.md) and [triple](three_balance.md) comparisons give the odd rate 1−2eᵢⱼ and determinant rate 1−4R/3. The tests verify both identities as operators restricted to the entire singlet sector.

Use the [finite edge convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean). Z is the expected log dimension of the colour representation on a cut. Sector uncertainty and the choice between two octet copies belong to the logical entropy. A single carries dimension 3, a pair carries 6 or 3, and a triple carries 1 or 8. Consequently

    Zᵢ = ln 3,    Zᵢⱼ = ln 3 + 2 eᵢⱼ ln 2,    Z_T = 4 R ln 2.

Assign each pair the nonnegative comparison weight wᵢⱼ = (1/2−eᵢⱼ) ln 2. On an active pair this is ln(2)/π times its mean [exchange action](../../SPEC.md#the-local-comparison) in radians after removing the common electric price. Other weights are inferred from terminal comparisons. No distant contact has been added. The incident sum at each holder is constant because exactly one other holder agrees. Thus a sum of weights crossing a cut changes by zero for a single and by −2Δwᵢⱼ for a pair. This recovers ΔZ on both. The pair fixes the gain whenever its odd rate changes.

## 2b · Reserve a triple

Suppose each holder corresponds to a piece of a common proper slice, with disjoint interiors and ordinary piecewise smooth boundaries. Use their actual unions. Almost every interface separates two pieces, counting the outside as another piece. For any triple T the area of every such interface cancels from

    I(A) = A_T − Σ_pairs in T Aᵢⱼ + Σ_i in T Aᵢ = 0.

An internal interface contributes 0−2+2, an exterior one 1−2+1. The same holds for changes, for arbitrary interface densities common to the cuts, and for additive volumes. Thus any one η with ΔZ = η ΔA on these seven cuts predicts ΔZ_T = 2 ln(2) ΔR. Colour instead gives twice this. Even replacing log dimension by a function s additive on independent factors preserves this discrepancy whenever s(2)≠0, since s(6)−s(3)=s(2) and s(8)=3s(2).

| Change on 012 | ΔR | Predicted ΔZ in bits | Colour ΔZ in bits | Excess in nats |
|---|---:|---:|---:|---:|
| [Steady](mirror_ranges.md) p=1/17 to 1/9 | −2/51 | −4/51 | −8/51 | −.0543645 |
| [Fixed adjacent action](held_pressure.md) −1/54 to +1/54 | 7/324 | 7/162 | 7/81 | +.0299508 |

The second comparison keeps every active mean price fixed at both stops. The change is visible on 02. The excess 2 ln(2) ΔR has absolute error at most 4 ln(2) ε for error ε on each repetition frequency. Even ε=.005 separates both results from zero with the same error allowance on each alternative. This presumes correct singlet preparation and readout. These two examples make no assumption about their physical volume. The triple is reserved from the calibration, though inferred from the same colour words.

## If only fixed-volume slopes must agree

At the [balanced reference](three_balance.md), hold the special ray's probability 12/17 fixed and vary the ten determinant-product probabilities from 1/34 each, untagged. For each complementary triple division T the corresponding product has no repeat on T. Any of the other nine gives R=2/3, since the third name is uniform and independent of two distinct names. For weight derivatives v summing to zero,

    I(Z)′_T = −(4 ln 2 / 3) v_T.

There are nine independent directions at release. Any six differentiable single-piece volumes leave a common derivative kernel of dimension at least three. Assume the kernel directions are admitted as tangents to jointly fixed-volume paths, as on a regular level set, and use additive volume for their unions. Choose any nonzero such direction and scale max |v_T| to one. For its maximizing T at least one of the seven residuals |Z′−η A′| is **at least 4 ln(2)/21 ≈ .1320 nats per unit transfer**. Fixed offsets for each region drop out. This part concerns launches. Arbitrary variations need not stay stationary after release.

The [regional Einstein comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L263-L280) asks for proper balls. Extending one colour rule to every one of these unions is a stronger hypothesis. Separate balls, different edge registers, or surfaces chosen afresh for each region escape this exclusion. The test establishes a conversion in nats per exchange radian. A conversion to nats per proper area, and its transfer to a source of gravity, remain open.

Replay from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.area_anchor` and the linked tests.
