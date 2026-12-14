# Would a different reference put both regions on the same exchange cost?

**No positive calibration of instantaneous mean contact costs works for both registers on every stationary direction in this family.** This statement covers every full-support reference on the ten stationary lines. It makes a stronger test than varying the ruler at a single reference. It does not assume that every perturbation used here represents matter on a matched proper ball.

[Certificate](reference_cost.json) · [Integer bounds](reference_cost.py) · [Tests](test_reference_cost.py) · [Measured inputs](branch_bounds.md) · [Two actual directions](nested_stress.md)

## 2a · Measurements fixed before changing the reference

Use the [Level 4 contacts](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the simultaneous A and B appointments and the common electric term fixed. On separate copies measure the two repeat rates at 290 and 483, the three middle branch frequencies and the [whole register](boundary_signals.md). Assume stationary preparations with common colour symmetry supported in the span of common two-colour planes. Allow all normalized reweightings of the ten stationary lines near the reference.

Write p for the ten weights and d for their multiplicities. The three middle probabilities are b = Bᵀp, with ranks D = (10,8,8). The [certified calibration](branch_bounds.md) supplies B and two 10-component columns x,y of odd probabilities on the active outer and inner contacts. Other contacts give these same mean costs at their visits by the [stationary identities](live_source.md). Write

    l = (1−1/√7)/2,   h = (1+1/√7)/2,   u = B(0,l,h)ᵀ = (x+6y)/7.

The entropy readings resolve each branch uniformly within its multiplicity. This uses the specified outcome register even if an additional coherent analyser could distinguish more. In nats, on any variation with Σδp = 0 the outer and middle readings are

    W = −δp · log(p/d),     M = −δp · B log(b/D).

## 2b · What one common stress would force

Test the [leading ball normalization G2](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L283) with finite-size corrections set to zero. The same event, rest direction and material stress must give W and M with fixed positive multipliers. Suppose this stress depends differentiably only on the undisturbed instantaneous **mean** costs, increasing with a nonzero nonnegative combination of the two measured odd rates. Then, up to a constant column, both entropy gradients must point along the same such combination of x,y.

The spaces spanned by (1,x,y) and by B intersect in exactly (1,u). They share these two columns. The first four rows of (1,B_symmetric,x,y) have nonzero determinant of magnitude above .02. Each input uncertainty is ≤10⁻⁹ and the determinant uncertainty is at most 72 × 10⁻⁹ by expansion. Thus the sum has dimension at least four, forcing both spaces to have dimension three and their intersection dimension two.

Consequently a successful reference would need both

    pᵢ ∝ dᵢ exp(−λ uᵢ),     bⱼ ∝ Dⱼ exp(−μ zⱼ),     z=(0,l,h),

with λ and μ positive. A change in units or in either radius cannot remove these conditions. Set r = 5b_L/(4b_S) and t = 5b_H/(4b_S) for the symmetric, low and high outcomes S,L,H. The second equation requires r = t^(l/h).

## Why this fails on the whole positive half-line

For all λ ≥ 0 the first equation gives **r < 1 and r¹¹ < t⁵**. Since l/h < 5/11, if t < 1 this puts r strictly below the required value. If t ≥ 1 the first inequality suffices.

* From 0 to 160, cover the interval by 3,200 closed intervals of width 1/20. The three sums before normalization use nonnegative entries dᵢ Bᵢⱼ. Bound L at the left edge from above and S,H at the right from below, carrying all calibration errors. The largest enclosure for r¹¹/t⁵ is .5112. These are interval checks throughout each bin.
* For λ ≥ 160 the completely symmetric line contributes exactly 21 to S and zero to L,H. The other 171 dimensions give L ≤ 171 exp(−.099λ). The seventh line alone gives H ≥ 4 exp(−.133λ). Substitution bounds the ratio by a constant times exp(−.424λ). Both inequalities already hold at 160 using e > 2.
* Every exponential used in the finite check is enclosed using (1+x/n)ⁿ ≤ exp(x) ≤ (1−x/n)⁻ⁿ for |x| < n = 2²⁰, with outward rounding to multiples of 10⁻²⁵ after every squaring and product. Integer powers suffice for the comparisons.

**The sign is essential.** Allow the inferred stress to decrease with this positive action combination. At λ = −110 the same bounds give t > 1 and r⁹ < t⁴. At −140 they give t > 1 and r¹¹ > t⁵. Throughout this interval t stays above one. In 5H−4S every positive term has u > .41 and every negative term has u < .25. The positive terms therefore grow faster as λ decreases from −110. Since 4/9 < l/h < 5/11, continuity guarantees an inverted solution. Numerically λ ≈ −126.65 and μ ≈ −4.0135 with radius ratio (λ/μ)^(1/4) ≈ 2.370. Its smallest population is about 9 × 10⁻³³. This is a mathematical control with no evidence for the sign reversal.

The result concerns exact leading terms, these registers and two-sided access to all nearby stationary weights. A restricted source family, independent finite-region errors, material work outside these mean costs, or a source determined by [time correlations](cost_history.md) needs its own test. The [finite calibration discrepancy](scale_conflict.md) concerns the actual supplied reference only. No change of repair law follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.reference_cost"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_reference_cost"
~~~
