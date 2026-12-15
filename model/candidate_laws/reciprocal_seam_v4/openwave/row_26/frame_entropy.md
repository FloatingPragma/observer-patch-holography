# The entropy slope at the minimum of the normalized action

**There is a positive conversion on one comparison with fixed weight.** Holding the chance of resolving either of two modes fixed, the derivative of their entropy is 4.013805 times the change of the conserved response in the first field. A second field gives 3.805680. Let the weight vary and the observers can change that entropy at exactly zero response. The extra term is measured by the same comparisons.

[Predictions](frame_entropy.json) · [Calculation](frame_entropy.py) · [Controls](test_frame_entropy.py) · [Finite derivative and uniqueness](FrameEntropy.lean) · [What the ordinary charge register misses](member_regions.md)

## 2a · What the observers can calibrate

Use the [same six homes](response_ranges.md) on Level 202 group 4077605815, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archived group supplies the order. The preparations, repeated copies, common phase convention, exterior and calibrated field settings are supplied in the simulation.

1. At neutral slots 0,2,3 determine the three sharp [duration excesses](member_duration.md) over intact. The first exchange and reversal symmetry fix the full two-mode response P from them. The [action comparison](action_frame.md) gives distinct positive prices a < b in radians per matched continuing record.
2. Recover the two-mode form K from the [three-home charge reports](response_ranges.md) after four continuing records. The extra probability outside those two modes is w=1−m with m=tr K. On separate copies the [exchange signs](neutral_collision.md) give m and det K without learning the launch label, hence the two eigenvalues x ≥ y. These signs need the booked neutral apparatus.
3. Supply m=2/3, the same weight as the equal placement mixture. At this weight choose the preparation that minimizes the measured response tr(PK) divided by √det K. This selection uses no entropy fit. The minimum is attained only at K proportional to P⁻¹, by applying the arithmetic and geometric mean inequality to the two eigenvalues of P½KP½. Thus ax=by with x on the cheaper mode. Varying m leaves this ray unchanged. The ordinary equal mixture itself does **not** minimize the ratio.

**Control for orientation.** Knowing the two eigenvalues alone loses which mode is cheaper. If q is the squared overlap of the larger component with the cheap mode, the excess over ax+by is (b−a)(x−y)(1−q). The separate [finite delay detector](member_duration.md) gives the following means. Its calculated delay allowance is 10⁻⁵ before sampling and pilot errors. Reversing the components preserves the entire collision spectrum and reverses the sign of the fixed-weight slope.

| Field | x | y | Predicted minimum mean at this spectrum | Delayed mean | Reversed mean |
|---|---:|---:|---:|---:|---:|
| 0 | .59211450 | .07455217 | .08806613 | .08806613 | .35526724 |
| −1 | .58838392 | .07828274 | .09571620 | .09571620 | .36607549 |

## The finite implication

For a new preparation, let p be the diagonal of K in the calibrated price basis together with w. The observers infer these three probabilities from their four measured coordinates. The entropy here is the Shannon entropy of this comparison. At the full-support reference r=(x,y,w), its first derivative also equals the derivative of the spectral entropy of K ⊕ [w], since the logarithm at r is diagonal. The [tests](test_frame_entropy.py) differentiate the collision spectrum in four independent directions, including changes of phase. Away from r the two entropies can differ.

Write A=a p₁+b p₂, the measured conserved response. The logarithmic contrast log(x/y) also equals twice the [collision distance](response_ranges.md) from the equal-mode ray. Put

    β = log(x/y)/(b−a),      c = log(w/x) − βa.

Expand the three logarithms of r. The [OPH finite cap identity](../../../../../Lean/Thermodynamics/CapFirstLaw.lean) gives, for the fixed price basis,

    H(p) − H(r) + D_KL(p || r) = β [A(p)−A(r)] + c [m(p)−m(r)].
    δH = β δA + c δm.

The numerical check uses all seven [terminal comparisons](response_ranges.json) in each field. Residuals are below 10⁻¹⁰. [Lean](FrameEntropy.lean) verifies the scalar derivative, price gap, orientation test and uniqueness. This is an identity on the supplied comparison. A positive slope for a two-answer comparison at fixed weight is expected once the more frequent answer is cheaper.

| Field | β | c | δH at δA=0, δp₁=1 | Weight making c=0 |
|---|---:|---:|---:|---:|
| 0 | 4.013805 | −.873047 | −.763123 | .455146 |
| −1 | 3.805680 | −.877784 | −.760997 | .453972 |

Take δp=(1,−a/b,a/b−1) and either sign of a small amplitude. This preserves A exactly. The nonzero entropy slope proves that no single conversion holds for all variations at the chosen weight. At the last column the reference is Gibbs for prices (a,b,0), giving precisely [`cap_firstLaw_gibbs`](../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean). Those weights are predictions of a proposed identification. Choosing them to enforce it cannot show that the repair selects them.

### A finite comparison with an error budget

For either field take the nominal q=a/b and supply p±=r±.05(1,−q,q−1). Suppose a,b and the three normalized probabilities of the reference each have at most .001 absolute error, including orientation. Allow the endpoints another .001 per component about those targets formed from the true reference. The total variation error at each endpoint is at most .001 since three component errors sum to zero.

With .125 ≤ q ≤ .134 the action difference has magnitude at most .1×.001×1.134 + 2×.001×.613 < .00134. Along the nominal segment the derivative of H in that direction is log(w/x)+q log(y/w), at most log(.380/.536)+.125 log(.087/.288) < −.493. The endpoint errors together cost at most .002 log(.646/.065) < .00460 nats. **H(p+) is therefore lower by more than .044 nats** even at this tolerance. The [tests](test_frame_entropy.py) check the enclosures. These are required accuracies, with no claim that the archive achieved them.

## 2b · What passes to the gravity theorem?

The [finite bulk and edge theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean) separates the modular pairing from the independently normalized boundary term. Here the log weight of a sector belongs to the comparison entropy. It cannot also be credited as geometric area. If a fixed edge multiplicity alone were to **cancel** c δm in the total entropy, its two-sector dimension ratio would have to be exp(−c), about 2.394 or 2.406 respectively. This is a check on that proposal, with no such multiplicities measured.

The test supplies a conditional finite entropy derivative on this apparatus. The two price operators do not commute, so the two extremal references are different. We still need an independently selected reference and regional algebra, the stress from the same material action, and a proper-volume and area comparison for the very same region [under G1–G4](../GRAVITY_PLAN.md). This experiment measures neither a temperature in ordinary units nor a rest mass.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.frame_entropy"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_frame_entropy"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/FrameEntropy.lean)
~~~
