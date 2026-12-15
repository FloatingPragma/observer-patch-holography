# An exchange sign the source holders can read

**G and H can replace the preparer's lottery label with one exchange sign.** Keeping this sign gives the most position information of any disclosure of the specified invariant colour mixtures. At a fixed calibration its curvature slope reverses relative to the lottery in all four trials. Calibrating by the changing source variance instead gives positive slopes for both readers. Their magnitudes remain different.

[Joint readings](source_sign.json) · [Reconstruction](source_sign.py) · [Direct sign trials](test_source_sign.py) · [Shape comparison](sign_gains.md) · [Input frequencies](source_metric.json)

## 2a · Record at one, disclose at twelve

Use the [same nine holders](nine_markers.md), Level 202 `level202-r3000`, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Use the [ABCDF settings](spot_counts.py), tag and [matched writes](spot_metric.py) of the position comparison. At initial GH flux j, the exterior at H,I is (1+j, 8−k−j), k=1 for tag 4 and 4 for tag 5. Keep it fixed within each comparison. These are simulated follow-ups with supplied launches, sign instrument, local count alignment and repetition.

At cut 1 measure the whole GH exchange sign with projectors onto the even and odd subspaces. Resolve no individual colour. Both occupants have equal charge. The sign comparison requires no flux change. Withhold the result from the release. At cut 12 pool all nine marker reports, then ask G and H for their sign on the same trial. Count both signs. The sign measurement leaves the pooled launch unchanged because the [colour preparation](relay_entropy.md) is a mixture of the uniform even and uniform odd sectors. Keep the initial sign separate from the odd frequency s after DG in the **unmarked calibration**. With t=s−1/3 the initial odd probability is p=1/3+2t.

Let E and O denote conditional terminal probabilities at a particular station given even and odd. The receiver can predict them independently from the two unlabelled launch settings by solving P=(1−p)E+pO. In the upper trial at j=0 with t=0, the conditional probability of an odd sign given a sighting is .333333 at B, .280796 at C and .465465 at D. Absolute errors of .0001 on each joint frequency cost less than .005 in each conditional fraction. The test propagates the six even and three odd inputs independently. All fourteen settings and four withheld launches agree with the prediction within 2×10⁻¹² on calculated probabilities.

## Which labels can the sign replace?

Suppose each label selects a mixture of the same two uniform sectors, independently of marker position. For label i with probability wᵢ and odd fraction pᵢ, disclose i after an odd result with probability wᵢpᵢ/p, after an even result with probability wᵢ(1−pᵢ)/(1−p). This exactly reproduces the joint law of the label and any terminal report. In particular the preparer's distinct-name probability is 2p. Report distinct always on odd and with probability p/(1−p) on even.

For each fixed t this randomization is independent of the spatial setting. Splitting outcomes in fixed ratios preserves the spatial Fisher matrix, and [merging](SourceReveal.lean) can only reduce it. Subtract the same undisclosed information on both sides. The sign therefore maximizes the extra **unnormalized** spatial Fisher information in this class. This argument does not order curvatures or their derivatives, since the randomization changes with t. It excludes disclosure of an oriented colour frame, information correlated with the marker launch, and labels that prepare coherence between the two sectors.

## Two different scales for the same observations

Write q=q₀+bt for the probability of the disclosed answer, either odd (q₀=1/3, b=2) or distinct (q₀=2/3, b=4). For one terminal outcome of probability P the posterior answer probability and the total increase in spatial information are

    f=q+q(1−q) (∂ₜP)/(bP),       g=Σ P ∇f ∇fᵀ/[f(1−f)].

The ordinary Fisher difference is also the weighted mean of the two conditional Fisher matrices minus the pooled one. Use only the interior where both labels occur. At s=5/12 the lottery always gives distinct, and this normalized lottery comparison is singular.

Use the central variance scale v₀=q₀(1−q₀)/b² for all t, or re-evaluate v(t)=q(1−q)/b² on each preparation. Divide g by the chosen scale. Since v is spatially constant, the scalar curvature with varying normalization is v(t)/v₀ times that with fixed normalization. At the reference add 3R to the fixed slope for the sign and subtract 6R for the lottery.

| Tag and j | Sign R | Sign slope fixed | Lottery slope fixed | Sign slope varying | Lottery slope varying |
|---|---:|---:|---:|---:|---:|
| 4, 0 | 1885.06 | −5448.47 | 11372.72 | 206.70 | 118.84 |
| 4, 6 | 2696.07 | −7622.78 | 16073.45 | 465.42 | 389.15 |
| 5, 0 | 12.52 | 1237.49 | −497.33 | 1275.04 | 1493.60 |
| 5, 3 | 1722.42 | −3413.93 | 9638.20 | 1753.34 | 1659.78 |

The replay differentiates the [curvature calculation](source_metric.py) at t=0. Central differences agree within .02 on these coefficients. This is a numerical check on the given probabilities. A bound on the [fractional change of metric shape](sign_gains.md) addresses another observable. It supplies no finite sampling guarantee for curvature.

**2b · Limit.** Interpreting either scale as a physical length would require an independent clock or ruler comparison. Under a common three-dimensional Riemannian interpretation the leading fixed-volume small-ball area slope is −2πR′/15 times the fourth power of the reference radius. The records establish no such physical area calibration or stationarity.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.source_sign"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_source_sign"
~~~
