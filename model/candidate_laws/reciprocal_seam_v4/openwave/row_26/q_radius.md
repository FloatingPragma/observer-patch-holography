# Can the measured field supply the entropy slope of any round vacuum region?

**The direct local identification fails for every centre and radius.** Q's first record has slope ln 2 ≈ .69315 nats per unit increase in its nonzero rate. If a common three-dimensional optical calibration applies directly to the eight measured displacements, the field contribution is at most .30740 at unit action transfer. The gap exceeds .3857 nats for the exact coefficients. This tests one assignment of bulk entropy, energy and distance. It leaves other assignments and the existence of gravity open.

[Exact changes and pilots](q_radius.json) · [Calculation](q_radius.py) · [Separate flux check and control](test_q_radius.py) · [Finite bound in Lean](QRadius.lean) · [Physical area test](q_implication.md) · [Simultaneous receivers](q_joint.md)

## 2a · Obtain energy changes without using entropy

Use the [four-outcome release](q_release.md) on Level 202 r3000, release `20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. Q records the electric reading on 1597177412→1597177456. Define p by the fraction with a nonzero first answer. At p = ½ the slope of its three-answer entropy is ln 2. The complete two-answer history has zero slope. The choice of region and of the record that represents its bulk entropy matters.

Compare the [first-write field energies](q_profile.md) across AC and BD versus AD and BC with equal weights within each pair. The derivative in p is m/8748 in action units. The sender on Q's directed side has m = 52. After that first record take fresh copies of each word. The adjacent teams add one unit circulation on one neighbour at a time. Read the change on a different sender edge after one further write. All four outcomes give the same coefficients v.

| Neighbour in the recorded chart | 0 | 1 | 2 | 6 | 10 | 12 (Q) | 13 | 14 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| m | −32 | −34 | 2 | 2 | 2 | 4 | 2 | 2 |
| 18v | 2 | 1 | 1 | 1 | 1 | 2 | 1 | 1 |

The [receipt](q_radius.json) gives the directed addresses and the readout for each probe. Two twin links enter each doubled coefficient. Everything else has zero slope. The total over sender and neighbours is zero. For this redistribution the relevant quantity is the **difference** between each neighbour's modular weight and the sender's weight.

## 2a → 2b · Which hypotheses are being tested?

1. Identify the first trit entropy slope with the matter entropy slope in a spherical vacuum region. Keep its reference and metric fixed for this matter variation. Use the conformal first law with no separate boundary or nonconformal term.
2. Let N be the common proper duration corresponding to these field appointments. Supply a fixed map from each face to a bulk location. Assign it the whole corresponding stress-energy increment Z ℏ m/(8748 N), with one positive transfer factor Z. This assumes the same clock and no other contributing source or changing projection. A [phase calibration](q_action.md) tests part of this identification.
3. Measure distances on the comparison slice in units cN. Test whether the displacements of that energy are also the ones probed by the [scalar optical form](surface_metric.md). An independently reconstructed bulk might place them much farther apart.

The conformal ball weight b, before the factor 2π, has gradient of magnitude at most one. For a flat ball of radius R it is (R²−r²)/(2R) inside and zero outside, with r the proper radius. See [Jacobson, equations 10 and 16–19](https://arxiv.org/pdf/1505.04753#page=3). Its uniform three-space integral gives [the OPH small-ball coefficient](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L27-L54). The measured source varies across the region, so use the full weight here.

This test also works on the symmetric slice of a de Sitter diamond within a static patch. Write L for the curvature radius and a = R/L ≤ π/2. Substitution of the area radius L sin(r/L) in the [Jacobson–Visser generator, equations 2.1–2.5](https://arxiv.org/pdf/1812.01596#page=7) gives the proper normal component

    b = L [cos(r/L) − cos a] / sin a.

Its derivative has magnitude sin(r/L)/sin a ≤ 1 inside. The anti-de Sitter expression L [cosh a − cosh(r/L)] / sinh a obeys the same bound. Extending by zero preserves continuity and the bound in all three cases. Here a is the proper radius divided by the corresponding curvature length. This supplies the geometric kernel under the stated vacuum hypothesis. It establishes no duality or choice of physical vacuum for v4.

## A necessary range for every such region

Let dᵢ be proper distance from the sender to neighbour i in units cN, and xᵢ = Z(bᵢ−b_sender). Then |xᵢ| ≤ Z dᵢ. The same inequality holds for a fixed distribution of energy per face if dᵢ bounds the mean distance in a pairing of its normalized nonnegative spatial profile with the sender's. Apply the bound separately to each paired point and average. A single centroid distance is insufficient in that case.

For agreement the measured derivatives require

    Σ mᵢ xᵢ = 8748 ln 2 / (2π) = 965.060115… .
    Σ |mᵢ| = 80,               Σ mᵢ²/vᵢ = 30528.

The sums here exclude the sender. Therefore Z max dᵢ ≥ 12.06325. Completing squares, or applying weighted Cauchy–Schwarz, gives the stronger requirement

    Z² Σ vᵢ dᵢ² ≥ [8748 ln 2 / (2π)]² / 30528 = 30.507764… .

[Lean](QRadius.lean) checks the implication through a strict lower bound of 30.5 given the stated slope, Lipschitz inequalities and measured coefficient sum. It does not assume the Einstein equation or a Planck conversion. The numerical calculation verifies the coefficient sum independently of a choice of radius. In particular the bound persists if the entire clock and ruler calibration is rescaled together.

For the specific local interpretation ½ Σ vᵢ d⃗ᵢ d⃗ᵢᵀ = I in k proper spatial dimensions, the sum is 2k by taking the trace. Here the vectors must have lengths at least the separations used in the bound. The experiment fixes v, while this optical identification is a hypothesis.

| Assumed interpretation | Maximum absolute slope at Z=1 | Minimum Z required |
| --- | ---: | ---: |
| Two physical directions exhausting the distances | .250987 | 2.76169 |
| Three physical directions on the same stencil | .307395 | 2.25491 |

With errors at most 10⁻⁶ on each signed electric answer the pilot difference can err by 2×10⁻⁶. Each v is at least 1/18 before errors. The slope bounds increase at most by a factor (1−36×10⁻⁶)⁻¹ᐟ² at fixed measured source and entropy slopes. If those slopes also have errors, compare a lower confidence bound on the entropy slope to the upper energy bound using the measured m uncertainties.

**Control.** Place all gains at a flat ball's centre and both losses on the rim. The positive sum is 66/8748. Choosing R = 8748 ln 2/(66π) ≈ 29.24425 in units cN at Z=1 reproduces the slope exactly. The construction violates the local trace constraint. Fitting one radius to one entropy change cannot establish the physical correspondence.

## One independent comparison to make next

If the two-dimensional optical trace holds transversely and a third component adds in quadrature at Z=1, the v-weighted root mean square of that component must be **at least 6.9075 cN**, since Σv = 5/9. Survey these same eight separations using independent delays or ranges. A third direction on a material guide alone supplies no measurement of these energy displacements. Alternatively identify a further stress term or a different regional entropy and predict both readings before collecting new copies. The physical region, fixed-volume stationarity and source calibration are still needed for OW-26.

Replay from the repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_radius`. From `Lean/` use `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/QRadius.lean`.
