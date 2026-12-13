# A charge-only comparison of coherent and marked strict repairs

[Counts](coherent_cost.json) · [Experiment](coherent_cost.py) · [Checks](test_coherent_cost.py) · [Sharp comparison and conventions](formation_cost.md)

**Keeping the strict alternatives coherent raises the mean energy above
the marked preparation by exactly g = π/4 radians per visit** on one
isolated registered v4 contact. Two charge frequencies at one visit suffice
to estimate this difference on the short branch. A second visit tests
the prediction. Both comparisons require matched fresh preparations.

## Who compares what

Take holders 1559614104 and 1559614128 from the [Level 202
record](../slice202/long_13952.json) at radius 13,952, seed 2026120202,
release 20261203-electric-seams-v1, manifest SHA-256
da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07.
Their respective home loads are double D and vacancy V. The archive
provides that address and preparation class. The following are simulated
repetitions of a fresh strict opening. An archived sharp outcome cannot
recover the coherence of the unmeasured opening.

Orient D → V. Supply incoming field f, isolate this pair, and hold its
charge minus internal outflow (−3−f,f) and all spectators fixed. After
the opening each holder counts continuing visits from release. Measure
where the lower L is at the agreed stop. With U the occupied neutral,
the [strict write](../../../reciprocal_seam/electric.py) returns
(UL − LU)/√2 including the respective fields f+3 and f. Both private
collar outcomes give that same normalized vector. Keeping the two arms
indistinguishable requires no separate copy of L's location or field.

* In the marked bank, record L's location at release. Retain both outcomes.
  Report the frequency p of changing location by visit one.
* In the unmarked bank report the frequency q of L at V at visit one.
  An unread mark at release reduces q to 1/2. Flipping the relative
  amplitude sign instead reflects q about 1/2.

## Invert one visit and predict the next

In LU, UL order, the [registered generator](../../SPEC.md#the-local-comparison)
up to a scalar is −gX−dZ, with d = (2f+3)/72. X exchanges the entire
pair including its field. Write w = √(g²+d²). Its centred square is w²I.
Direct evolution gives p = g² sin²(w)/w² and q = 1/2 + dp/g.
Thus, assuming the indicated strict sign, g positive and 0 < w < π/2,

    r = (q−1/2)/p,    t = √(1+r²),    w = asin(t√p),    g = w/t,    d = gr.
    p₂ = 4p(1−pt²),    q₂ = 1/2 + rp₂.

No value of g or f enters this inversion. The mean above the minimum is
w+g unmarked, w marked, and w∓d for the individual sharp arms LU and UL.
For **every integer incoming field separately**, w+g ≥ g+√(g²+1/72²)
> 1.57091912 on the registered generator. This inequality permits long
angles. The short-angle inversion does not. A common price cancels.

| f | Inferred g | Unmarked mean above minimum | Predicted q₂ | Measured q₂ |
|---:|---:|---:|---:|---:|
| 0 | 0.785322–0.785470 | 1.571752–1.572036 | 0.552703–0.552989 | 0.552899 |
| −1 | 0.785336–0.785468 | 1.570797–1.571056 | 0.517545–0.517804 | 0.517681 |

The seeded simulation samples binary totals from native probabilities,
2³⁰ trials per bank. Hoeffding with a union bound over 16 banks gives
simultaneous 99% coverage at radius 0.000061306 under independent copies
within each bank. This includes padding for rounding to twelve decimals.
Neither second-visit bank enters the fit.

## Test the assumed sign independently

Here supply the registered signed ratio r = d/g independently of the
fit. Even for an imperfect release let x denote its mean full exchange
and Cₙ the difference in probabilities of L at V between that release
and its location-dephased copy. Dephasing keeps both populations fixed.
Expanding the same two-mode evolution cancels the diagonal terms.
The real coherence contributes −rx pₙ, and the imaginary coherence
contributes a constant times sin(2nw). Since p₂/p₁−2 = 2 cos(2w),

    −x = [C₂ − (p₂/p₁−2) C₁] / (2r p₁).

This requires matched copies and resolved nonzero r and p₁. The receipt
gives −x > 0.9924 for both coherent banks and −x < −0.9939 on the
opposite-sign control. With z the initial LU minus UL population,
x²+z² ≤ 1 and w−dz ≥ g√(1−z²) by Cauchy–Schwarz. Hence −x ≥ a > 0
already implies mean elevation w−gx−dz ≥ 2ga, even with imperfect
population balance. The calibrated sign matters. Reversing d together
with the relative sign of the balanced source preserves every terminal
charge probability in this test.

All prices refer to the isolated pair per matched count. Identifying the
strict preparation in an unmonitored release, assigning energy to an
interacting collection, and calibrating an absolute rest price remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.coherent_cost"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_coherent_cost"
~~~
