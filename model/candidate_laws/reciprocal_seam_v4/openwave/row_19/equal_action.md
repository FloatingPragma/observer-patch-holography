# Do the same energy and a different correlation give the same source?

**They give equal conserved field energy. They cannot give equal integrated stress in both of the proposed compact ball readings.** On that prescription two independent changes that preserve energy would have to give the same ratio of entropy responses. One requires a ratio above 1.31 and the other below 1.19. This comparison needs neither a radius estimate nor a common detector gain.

**[The third region](shell_reversal.md) reverses the sign.** The two-region inference below is conditional. It cannot be extended to all three as a compact source with the same kernel.

[Calculation](equal_action.py) · [Results](equal_action.json) · [Checks and positive control](test_equal_action.py) · [Compact source test in the paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2550-L2569)

## What was compared

Use the Level 3 field experiment on the registered chart, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. These are simulated follow-ups with matter held. Reference, input family, access to copies and measurement schedule are supplied.

The two [signed impulses](../row_26/flux_pair.md) on 84–87 and 121–126 displace four unit-area faces with no initial electric change. Their conserved excess energy under the [free action](../row_26/crossing_action.md) is the mean of x²+y². On separate copies observer 124 records three squares after two counts. [Observer 73](../row_27/direct_marks.md) instead records the raw flux square at three stops and also times the marked signals. Both can infer the three second moments of x,y. Both use the **same** vacuum calculation to predict the entropy slopes of the original eight- and twelve-face registers at launch. They check the moments independently. They do not independently establish a spatial interpretation of those registers.

| Ensemble | x²+y² on average | Mean xy | Eight faces | Twelve faces |
|---|---:|---:|---:|---:|
| Same signs | 2 | 1 | 6.365698 | 6.936053 |
| Opposite signs | 2 | −1 | 6.305316 | 6.846556 |
| Independent signs | 2 | 0 | 6.335507 | 6.891305 |
| Held mixture | 1.25 | .3 | 4.261278 | 4.657768 |

Readings are derivatives in nats per unit admixture at the same reference. In the held mixture y is x/2 with probability .8 and −x/2 otherwise, with x a fair sign. Compare the following differences at each aperture.

* U is same signs minus opposite signs.
* V is the held mixture minus five eighths of the independent-sign derivative. The latter corresponds to using the independent impulses with probability 5/8 and blank otherwise.

Both changes have zero net action energy. Both are differences of allowed positive preparations. Neither needs a negative-energy preparation.

## A test of the source identity

Suppose both regions enclose all changed stress. Require a first-order reading Sᵢ = Aᵢ M + Bᵢ I with coefficients fixed across preparations. Here M is total source variation and I one common spatial moment. This includes the [ordinary compact small-ball kernel](regions.md#two-ways-to-test-the-compact-source-claim) and the [spherical kernel](../row_26/shell.md) for a compact source, including an unknown gain per region. No positivity of the individual moment changes is needed.

If equal action energy fixes M on these comparisons, both difference columns must be multiples of the same vector B. Hence U₁₂/U₈ = V₁₂/V₈. The hypothesis fails.

| Measurement calibration | Error per slope | Ratio for U | Ratio for V |
|---|---:|---:|---:|
| 124, two faces and a seam | .0022 | 1.3135–1.6773 | 1.1375–1.1889 |
| 73, three stops with tighter square errors | .00088 | 1.4118–1.5567 | 1.1526–1.1732 |

Use the gain and square allowances in the first experiment. For 73 this test tightens the assumed excess-square error from 10⁻⁵ to 10⁻⁶, with the same 10⁻⁷ per impulse calibration. The looser precision alone does not certify the second row. Both calculations fix the reference coefficients. Each numerator and denominator is positive even after errors of 2ε on U and 13ε/8 on V. The bounds divide the smallest allowed numerator by the largest denominator and conversely. The checks also run a compact control with an actual common source and different second moments, allowing unequal gains. Its ratios agree.

## What would a two-ball interpretation cost?

Make the stronger assumption that both readings have the same positive calibration and use the flat small-ball weights S(R)=K(R M−I/R). Take R₈/R₁₂=k with 0<k<1. Let H denote the independent-sign readout. The loading common to the readings cancels:

    (M_same−M_opposite)/M_independent = (U₁₂−k U₈)/(H₁₂−k H₈).

At 124's allowances the right side lies between **1.23% and 6.88%**. For nonnegative contributions I≥0 the ratio k must be at least the largest S₈/S₁₂ across the preparations, hence above .9203. This raises the lower limit to **2.39%**. To check the intervals, increase or decrease the numerator by 2ε(1+k) and the denominator by ε(1+k) in the adverse directions. They stay positive. Each ratio of affine functions is monotone or constant, so the endpoint limits suffice. These bounds use only two regions and the stated kernel.

These are conditional requirements on a proposed interpretation. No proper radii, excess gravitating mass or galactic force were measured. The tested action density has all its extra energy on the four faces at launch. A reconstructed source could extend outside the regions, the entropy convention or proper-ball calibration could differ, or the first-order approximation could have appreciable error. A claim of extra gravity requires independently showing which contribution remains, with its amount and spatial response at ordinary coupling. A two-region discrepancy alone does not establish that claim.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -m "$p.equal_action"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_equal_action"
~~~
