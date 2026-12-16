# Two decisions on the same field

**The first reply now chooses the second measurement.** On the specified family of independent guide pairs, the four joint probabilities approach those of the free scalar comparison. At 384 sweeps per delay unit and 1,024 equally weighted copies the largest difference for any event in this table is about **0.0000253**. With one copy it is **0.0473**. Both calculations use the very same two-point input.

[Probabilities](field_sequence.json) · [Replay](field_sequence.py) · [Tests](test_field_sequence.py) · [Fixed finite histories](field_histories.md) · [Fourth-moment control](paired_moment.md)

## 2a · Supplies and readings

Begin with the [binary returns](screen_return.md) on each of two controlled long paths and the fixed-inventory comparison of [the paired measurement](paired_moment.md). Use one common preparation for the two decisions. Each guide counts two continuing writes per sweep. For N sweeps per chosen delay unit the two profiles, supported inside |t|<1, are

    f(t) = exp(1−1/(1−t²)),     g(t) = t f(t).

Use t=n/N centred on sweep N, so no negative local appointment is needed. Let B(f) be √π/2 times the sum of f(n/N)J(n) over the selected appointments, with J the fixed-inventory pair operator. This is a directional probe of gain ½. At one spatial origin the same continuum covariance describes a probe of π times the canonically normalized free scalar in the [angular construction](../row_28/current_field.md). This comparison alone tests no spatial separation. With M independent pairs use the sum of their operators divided by √M. Write U(f) for the exponential of i times that sum.

The first sign r uses the two measurement operators (I+rU(f))/2. On the surviving preparation choose v=g if r=+1 and v=f+g if r=−1. Use (I−isU(v))/2 for the second sign s. Count all attempts. Each pair of outcome operators preserves total probability. The order of actions matters, and substituting a fresh release after the first reply changes the experiment.

**This calculation assumes controlled exponentials, access to both profiles and feedback.** A [turn sequence](guide_control.md) now constructs the exponentials to arbitrary accuracy on duplicated neutral guides. It requires controlled scheduling, storage and time. The two profiles overlap. A physical implementation would need coherent control or storage and time to respond. This is a prediction for sequential interrogations of prepared modes. It is not a report of two successive disjoint exposures in a Level 202 journal. For strictly disjoint smooth windows the imaginary comparison below vanishes.

## From four local probabilities to a prediction

For u,v in {f,g} form the Gram matrix from the measured comparison,

    C_N(u,v) = (π/4) Σⱼₖ u(j/N) v(k/N) W_{j−k}.

The [finite reader](screen_return.md) covers every needed lag through 766. On a single pair the relevant space consists of the blank Ω and the two returned vectors with this Gram matrix. B(u) sends Ω to its vector, and maps any return vector back to Ω times the appropriate inner product. Hence ‖B(u)‖=√C_N(u,u) on this space. No choice of Gram factor matters.

For a separate two-kick interference experiment let a²=C_N(f,f), b²=C_N(g,g). The measured order convention gives

    ⟨U(f) U(g)⟩ =
    [cos(a/√M) cos(b/√M) − C_N(f,g) sin(a/√M) sin(b/√M)/(ab)]ᴹ.

The rightmost kick acts first. Reversing it with the other kick conjugates this reading. For the adaptive test expand the squared norm of each outcome word. Evaluate each ordered product on one copy with the blank and two vectors, then take its Mth power. [Tests](test_field_sequence.py) check both calculations against direct tensor products of up to three copies.

## A quantitative limit

For any fixed word of kicks on a single direction let L be the sum of the norms of their unweighted B operators, incorporating any signs or amplitudes. A copy with angular weight w uses √w times those operators. The blank expectation is even in √w because every generator switches between the blank and return spaces. The derivative of order four of the product has norm at most L⁴ by the product rule and unitarity. The quadratic coefficient is −q where

    q = ½ Σᵢ C_N(uᵢ,uᵢ) + Σᵢ<ⱼ C_N(uᵢ,uⱼ).

Here Re q≥0 by Gram positivity and |q|≤L²/2. Taylor's bound on the unitary product gives error at most w²L⁴/24 relative to 1−wq. Replacing that polynomial with exp(−wq) costs at most w²L⁴/8. Both exact factors are contractions. Telescoping the independent copies bounds the error by

    Σ_d w_d² L_d⁴ / 6.

This bound is for the **same finite covariance**. For the two-kick reading at N=384, M=1,024 it is below .000933. For any fixed finite list of smooth probes, bounded variances make maximal weight tending to zero sufficient. Each decision contributes finitely many ordered products. The [history argument](field_histories.md) then applies to every fixed finite feedback experiment on this menu, with appropriate angular convergence for spatial probes.

For the separate continuum comparison use the [distributional limit](../row_28/guide_current.md) with zero extension outside the support,

    4 C(u,v) = ½ ∫∫ (u(t)−u(s))(v(t)−v(s))/(t−s)² dt ds + iπ ∫ u(t)v′(t) dt.

The code integrates the exterior contribution analytically and checks the interior with 180 and 256 Gauss nodes. It gives C(f,f)≈1.04058938, C(g,g)≈.27778598 and C(f,g)≈.38617274i. Gaussian ordered expectations are exp(−q) using this limiting C. The quadrature is a numerical comparison. The convergence proof uses the analytic distributional limit.

| N=384 | ++ | +− | −+ | −− | Total variation from limit |
|---|---:|---:|---:|---:|---:|
| 1 pair | .4980645 | .2635802 | .0886395 | .1497157 | .047334 |
| 64 pairs | .5231515 | .2736016 | .1007312 | .1025157 | .000420 |
| 1,024 pairs | .5232059 | .2739415 | .1004631 | .1023895 | .0000253 |
| Free-field limit | .5232090 | .2739637 | .1004454 | .1023819 | 0 |

Total variation is half the sum of absolute cell differences on the unrounded entries. The table assumes the calculated probabilities and exact controls. It carries no claim of experimental accuracy, a physical copy count, an observed clock duration or convergence of the unmodified finite archive.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.field_sequence"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_field_sequence" "$p.test_paired_moment" "$p.test_return_memory"
~~~
