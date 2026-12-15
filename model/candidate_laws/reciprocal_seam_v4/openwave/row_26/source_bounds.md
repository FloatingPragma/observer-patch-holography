# The slope from disclosing the source label

**2a · Observer measurements.** At cut 12 on the [same nine holders](source_metric.md), each of the four calibrated panels has rank three for the extra information supplied by the arm label after dividing by the squared half-separation h² and taking the limit. The curvature slopes of this metric are positive and separated even allowing simultaneous errors in all [reported inputs](source_metric.json).

| Marker | Initial GH flux | Enclosure for dR/ds at s = 1/3 |
|---|---:|---:|
| 4 | 0 | (260, 735) |
| 4 | 6 | (860, 1740) |
| 5 | 0 | (4150, 4410) |
| 5 | 3 | (5010, 5290) |

The sufficient absolute error budget is **2 × 10⁻¹⁰ per raw probability** and **10⁻⁸ per squared launch norm**, with the remaining calibrations of the [fourteen-setting inversion](spot_bounds.md) held fixed. These are neighbourhoods of ideal predictions. A check with both tables identical would give zero information and cannot supply three directions.

## Independent contraction

For one outcome let \(p\) be its probability, \(u=\partial_s p/p\), \(a=du\), and \(g=\sum p\,aa^T\). The differential \(d\) here changes the launch coordinates. Define

\[
 K = d^2u + (dp\,a^T+a\,dp^T)/(2p),\qquad
 H=d^2p-dp\,dp^T/(2p).
\]

Completing the square in [the curvature calculation](source_metric.py) gives, with the same polarized cofactor \(B\) as in [the terminal comparison](spot_bounds.md),

\[
 \Gamma_i=\sum (p a_i K - p_i aa^T/2),\qquad
 \tfrac12 R\det g=\sum \big[p B(K,K)-B(H,aa^T)\big]
    - \sum_{ij}g^{ij} B(\Gamma_i,\Gamma_j).
\]

Indeed \(B((xy^T+yx^T)/2,(xy^T+yx^T)/2)=-B(xx^T,yy^T)/2\) by expansion of each minor. The probabilities are affine in the calibrated label, so \(\partial_s u=-u^2\), \(\partial_s a=-2ua\), \(\partial_s K=-2uK-aa^T\) and \(\partial_s H=pK+uH\). These identities give a direct interval derivative. The fixed local coordinate changes used here are independent of \(s\) and preserve the scalar. In each preconditioned frame Arb verifies \(0.999<\det g<1.001\). The value of this determinant depends on the frame. The rank, scalar curvature and its source derivative are invariant.

**2b · Scope.** These tests show sensitivity to an observer's source information on a specified family. They supply no physical length unit or identification of that information metric with ordinary spatial geometry. The bounds concern the rescaled small-separation limit, leaving finite-label results to [the original calculation](source_metric.md).

[Certificate](source_bounds.json) · [Calculation](source_bounds.py) · [Checks](test_source_bounds.py)
