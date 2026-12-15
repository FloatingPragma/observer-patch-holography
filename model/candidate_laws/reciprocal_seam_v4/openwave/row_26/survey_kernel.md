# Can one spatial distribution give both modular responses?

**Yes for two specified observer instruments on this guide.** A construction fixed from the population survey gives a slope of **1.208833245** on each unit ball. With a prepared reference and a two-band detector, the same local energy readings give the entropy derivatives for all changes of the input, including a travelling contrast. An extra pair comparison shows where the construction stops working.

[Survey calculation](survey_kernel.py) · [Rounded values](survey_kernel.json) · [Checks](test_survey_kernel.py) · [Moving test](moving_source.md) · [Band detector](score_algebra.md) · [Pressure instrument](overlap_pressure.md)

## 2a · Take the spatial readings first

Use the [5,113-holder signed survey](slab.md) at Level 4 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [six positions](../row_27/folded_guide.md) are those of 288,291,290,481,483,480 in that order, numbered 0…5. Use the chart of mean signed displacements throughout. An instrument retaining [both end reports](../row_27/joint_bend.md) has a different height coordinate and needs its own reconstruction.

**Construction rule.** Use the normal to the plane of the guide. On that line through each holder, allow effective positions in the convex hull of all participant locations. Require a common, translated, nonnegative distribution of integral one, with the reported holder at its mean. Take the member of this class with the greatest second moment about its holder. This is a supplied extremal rule. No entropy, voltage or pressure readings enter its definition. Allowing effective support between participants is crucial. Their convex hull need not be the physical volume.

The limits below are signed heights relative to each holder, computed before choosing the colour preparation.

| Holder | Below | Above |
|---|---:|---:|
| 288 | −.365461 | .138543 |
| 291 | −.346947 | .100625 |
| 290 | **−.321438** | **.062708** |
| 481 | −.357612 | .098256 |
| 483 | −.370355 | .136174 |
| 480 | −.367908 | .137358 |

For the upper support plane use participants (2885,727,385). For the lower plane use (4763,2724,1563) at 288,483,480, and (4763,2168,2724) elsewhere. The interval calculation verifies that **every** other participant is strictly on the inner side of each plane. The vertical intersects the specified triangle with all barycentric coefficients above .03. This proves the two limits, including which site restricts both. The test independently recomputes the hull from the entire population.

Write L≈−.321438280 and U≈.062707772 for the common lower and upper limits. For any height z in that interval, (z−L)(U−z)≥0. Taking its mean gives E z²≤−LU, with equality only at the two endpoints. The unique centred choice at equality is

    weight at L = U/(U−L)  ≈ .16323940,
    weight at U = −L/(U−L) ≈ .83676060,
    E z² = −LU ≈ .02015668.

This derivation concerns offsets normal to the guide. It places no maximum on general lateral profiles. A symmetric vertical profile inside this same hull has E z²≤U², which is already too small for the [stationary histogram test](regional_labels.md). Using half the extremal second moment would also fail.

## 2b · A prediction for the two central regions

Test a unit radius in this chart and one common time unit per continuing record. Supply the physical identification π/8 per unit local score in units c=ℏ=1, and the leading [flat modular kernel](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5334-L5364). These are hypotheses of this finite test. No global clock is assumed. The [last link has a different length](../row_27/folded_guide.md), so the earlier uniform-spacing argument cannot by itself calibrate the entire guide in this chart.

The centre-to-centre separation is one. Every other holder lies at horizontal distance at least one from either centre, excluding the centre itself. At each central ball c=2,3, integrating (1−distance²)₊ against each of the six translated distributions gives **exactly**

    Wcj = (1+LU) [c=j],
    β = (π²/8)(1+LU) ≈ 1.208833245.

Thus the modular reading required of any preparation change at fixed assignment is β δq_c. This is an operator coefficient for arbitrary changes, including opposite changes on the two centres. No fitted mixture of marker responses is used. The calculation uses the kernel integral directly, with no smooth-density approximation for the two layers. There is no demonstration of the error of using that kernel on these regions.

**Independent tests of the assignment.** A fractional clock change proportional to z² predicts the complementary fraction −LU of the action. A corresponding displacement at the two bends needs a [distributed support reaction or connecting stress](bend_action.md). The two layers are weighted copies of the same measurements. There are no two independently observed layers of stress. A symmetric pair at ±√(−LU) would give the very same unit-radius reading if the hull restriction were dropped. A radius of 1/4 with weight (r²−distance²)₊/r instead separates the two proposals by more than .025 per unit score. This is a forecast of spatial weights, without a second-radius entropy calibration.

## 1 and 2a · Can the unchanged exchange law realize the prediction?

Hold the exterior and all six charges fixed. Start immediately before B on 01,23,45. A serves 12,34. Repeat the two visits on fresh launches to the selected stop, counting continuing records including waits. Use independently prepared copies for different terminal comparisons. These are calculated follow-ups.

At B, write F=AB after removing common phases, and use the [four preparations](regional_labels.md) selected by simple modes of Re F + 2 Im F. Apply the [186 common rotations](ordered_reference.md). Choose the mixture to match the predicted score frequencies, changing neither the interactions nor the region weights.

| Input | Mode centre in 10⁻⁵ | Weight |
|---|---:|---:|
| 000012 | −17431 | .46615979 |
| 000001 | 46825 | .52590647 |
| 001122 | 200000 | .00533163 |
| Uniform | all | .00260211 |

The four exact weights solve the normalization, sum of pair odds, ordered correction and alternating probability at the independently specified β. The interval solution gives every weight above .0025. The same support calculation as in [the frequency bound](regional_labels.md) proves sweep repetition and both reflected readings. A separate construction propagates the six-holder modes, contracts the end letters and applies the rotations, with no thermal substitution in the output.

Record each ordered score label inside its degenerate group. On 123 and 432, before either visit, the 27 individual probabilities are proportional to exp(−βq). Alternatively retain all comparisons within each of the two bands separated by q=3/2. Coherences between the bands are then unavailable, and the [restricted modular generator](score_algebra.md) is βq plus a constant. It gives a nontrivial interference test under booked exchanges.

For any normalized input change with this instrument and reference fixed, the entropy derivative is β δq_c. This is the elementary first variation of the 27-label entropy or the von Neumann entropy on the two retained blocks. The four-bin entropy alone would lose the multiplicities. At counts one and two of the [moving test](moving_source.md) the predicted slopes on the respective triples are **+.60441662**. At that same stop the other region gives zero. Each nonzero change of the 27-label entropy exceeds .000002 nats for the positive admixture 1/300000. These calculations do not bound the number of detector trials required.

**What the withheld comparisons decide.** At B the three separate odd probabilities are .08949497, .13099692 and .22614975 on 12,23,13. The complete triple is distinguishable from a thermal one. Its [coherent entropy response](coherent_slope.md) differs. The [comparison across two histories](shared_scores.md) supplies the current. A [controlled comparison between neighbouring regions](overlap_pressure.md) also recovers the separate pressure. Writing the band before that controlled comparison changes the result. This distinction matters for any claim about a common set of records.

## Relation to the Einstein premises

The finite result is equality of a specified modular derivative and the spatially weighted material energy on two regions with a conditional normalization. This tests part of [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L267-L293). Selection of the preparation, normal support and its extremal width are supplied. The measurements do not force this support or the clock unit. The matter and support stress, calibrated areas at fixed proper volume, errors across radii and directions, universal coupling and actual clock and light predictions remain to be linked. No gravitational mass, Newton constant or OpenWave grade is inferred.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.survey_kernel"
.venv/bin/python -B -m pytest -q --pyargs "$p.test_survey_kernel" "$p.test_regional_labels" "$p.test_score_algebra" "$p.test_overlap_pressure"
~~~
