# Can choosing a different equilibrium save a fixed area?

**No single reference in this family can saturate both regional ceilings if the geometry ignores the correlation.** One square reading at observer 124 selects a comparison that increases the regional entropy by more than 4.25 × 10⁻⁷ nats. The mean energy added to the free field stays exactly the same.

**Scope.** The field experiment measures a correlation. The consensus spacetime test asks what area change would follow at fixed proper volume. Both volume matching and the geometric meaning of the boundary remain hypotheses.

[What would that area deficit imply about a source?](ceiling_mass.md) The implication requires independently justified static regional bounds.

[Bounds](two_ceilings.json) · [Calculation](two_ceilings.py) · [Checks](test_two_ceilings.py) · [Vacuum test](area_reversal.md) · [Finite ceiling implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1001-L1012)

## One reading selects the comparison

Use the [same Level 3 dipoles](flux_pair.md) on the inherited free field. The chart comes from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Apply local phase operations with externally coordinated amplitudes x,y on seams 123 and 171. Keep the draw out of the receiving register and hold matter fixed. These are supplied preparations.

Allow any centred joint distribution with ⟨x²⟩=⟨y²⟩=.001 and write q=⟨xy⟩. The four shifted faces have unit area, so the mean excess of the conserved field quadratic is .002 throughout. At count two on separate copies, [observer 124](crossing_action.md) measures the excess mean square r of the raw flux at face 7. Its shift is (x+y)/9. Hence

    81 r = .002 + 2 q.

If 81 r ≤ .001990, select the eight-face register and a centred Gaussian comparison with q★=.000030. Otherwise select thirteen faces and q★=−.000030. Keep both variances fixed. The register entropy is taken at launch on separate copies. With total error at most 4 × 10⁻⁸ on r, including the blank and gain, the inferred q is within .000002. This is a required resolution, with the marginal powers fixed exactly.

## Why even a non-Gaussian reference cannot escape

Each comparator gives an upper tangent for the entropy S of the chosen register. Positivity of relative entropy to the faithful conditional Gaussian comparator gives

    S − S★ ≤ ⟨−log ρ★⟩ − ⟨−log ρ★⟩★ = s★ (q−q★).

The central flux distribution stays fixed. The conditional Gaussian logarithm is quadratic, and q is the only second moment that changes in the displacement. To compute s★, add the comparator covariance to the cap flux block in the [modular integral](compact_action.md). Half the difference of its unit costs along (1,1) and (1,−1) isolates the cross coefficient.

| Faces | q★ | s★ ± .000110 | Minimum separation in q with reading error |
|---:|---:|---:|---:|
| 8 | .000030 | +.0133105 | .000033 |
| 13 | −.000030 | −.0186205 | .000023 |

The selected product s★(q−q★) is negative in either case. The error-free cut at q=−.000005 guarantees an entropy gain above 4.62 × 10⁻⁷ nats. Allowing the reading error leaves more than 4.25 × 10⁻⁷. In an independent entropy calculation with q=0 and a Gaussian reference, reversing the comparator sign on the same cap lowers the entropy.

## What this tests about gravity

Suppose a common reference saturates S+ηA ≤ C(V) on both caps. Require both comparisons to be admitted at fixed proper volume on their respective caps, with the same positive area calibration and no missing entropy terms. At least one cap must lose more than 4.25 × 10⁻⁷ in ηA. Subtract any independently bounded ceiling slack, excess and further measurement errors before claiming a strict sign. If mixtures with the chosen comparison are admitted at fixed volume, concavity gives at least the same fraction of the gain for every positive mixing fraction.

A geometry based solely on the unchanged [signed pulse responses](../row_27/direct_marks.md) or on total mean energy fails this test. This leaves the vacuum with zero launch variance, other preparation families and actual area and volume surveys open. No mass or gravitational coupling has been determined.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.two_ceilings"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_two_ceilings"
~~~
