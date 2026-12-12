# Does the one-quantum signal survive without selecting a source outcome?

**[Can one distant pair check the two-copy result?](../local_copies/README.md)** At 52–56 two ordinary meters compare repeated launches with the three source reports. The one-quantum signal occurs on about 2.054% of attempts. Comparing unequal ages exposes a stopped signal. An extra quantum leaves every mean unchanged but changes how readings vary together. The reconstruction needs calibrated moments to within one part in a trillion in absolute units.

Two teams repeat all three [catalogued strict openings](https://ldc.floatingpragma.ai/catalogue.html#memory) on the complete Level 1 chart. They keep every source outcome. They find a one-quantum component on **2.05384% of attempts**. It keeps its weight and its quantum correlation with the three private records at every free wait. A stopped signal would pass those tests too. Comparing a fresh copy with an older one rejects that alternative after one count.

[Choice record](DESIGN.md) · [Calculation](compare.py) · [Predicted reports](result.json) · [Independent tests](test_compare.py)

## Preparation and comparison

Use release `20261203-electric-seams-v1`, seed 2026120113, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart and contacts are archived. All the comparisons below are calculated follow-ups. On fresh copies put doubles opposite vacancies at 1–3, 10–11 and 25–66, nine compensating colours on other holders and neutral upper singles elsewhere. Use the stationary gradient and transverse ground. After a single ordinary strict service on each pair and one field comparison, [copy and reset](../capture/PROOF.md#all-locally-corrected-flags). Keep the three local bits coherent. Every coarse blank or nonblank flag contributes, with its local correction. Inhibit fresh blank service. In the delay apply only the registered free field rule. Ages count continuing comparisons from each team's reset, with the clocks matched as in c3.

On separate trials count exactly one quantum in total, assigning zero to all other outcomes. Call this fraction p. Then compare two independent copies of equal or different age. Mix corresponding radiation ports on balanced splitters. Record zero unless there are **two** quanta across all outputs. Otherwise record the parity sign of the difference ports. Also multiply that sign by the three local pointer swap signs to obtain a second report. Give the second beam a common phase, using two equal banks a quarter turn apart. No absolute phase, chosen packet or fitted gain enters these signs. Different ages require staggered preparations or ideal storage.

Let X be the unnormalised joint block with exactly one quantum and x its radiation marginal. For ages a,b the two averaged signs are

    F(a,b) = tr(x_a x_b),      J(a,b) = tr(X_a X_b).

Indeed difference parity swaps the incoming fields, since exchange reverses only the difference coordinates. On total two, competing input occupations 0+2 and 2+0 exchange with a relative factor exp(±2iφ). The two settings cancel them, leaving 1+1. The swap identity then gives the traces. One phase alone gives a spurious joint result above twice p² here. In the receipt divide raw counts by unit. Indices are phase, difference count 0 through 2, then pointer sign + or −. The missing probability has score zero.

For matched copies J exceeds F only if the joint block is entangled. For a mixture of pure products every radiation overlap squared contributing to F is multiplied in J by a pointer overlap squared at most one. A sharp irreversible mark on the address history leaves every field-only reading unchanged and gives J = 0.00007044 below F. One contact gives equality.

## Why the result survives changes in the preparation

For each positive transverse eigenvalue k the [electric recurrence](../quantum_flight/PROOF.md) is p′ = p − hkx, x′ = x + hp′, using x,p here for canonical coordinates. Set

    ν² = k(1 − h²k/4),     b = (νx + i(p − hkx/2))/√(2κν).
    b′ = Rb,               R = 1 − h²k/2 − ihν.

Substitution gives |R| = 1 for every positive action κ, chart and positive step with h²k < 4 on all active modes. On the declared canonical lift the absence of a conjugate term preserves each exclusive number block by a unitary rotation. Consequently p, J and F at equal ages are constant for **any** released input, including mixed ones. Omitting the second shear fails the test. This proves survival separately from creation.

For the pure opening, write d(w) = (R−1)α(Jw) for the released coherent amplitude of address word w with +3 on each moved seam. Its one-quantum row is d(w) times exp(−‖d(w)‖²/2) and the complex source coefficient. The latter can have arbitrary fixed phase, including the unknown stationary compensation. With nonzero weights on single movers the row rank equals the rank of the exposed seam rows of the curl matrix. This follows since the write map on the positive modes and R−1 are invertible there. The row Gram determinant here is six. Thus J = p² > F for all finite nonzero write strengths on those independent directions. Other common holds replace R−1 by R^l−1 and require the surviving rank to exceed one. Vanishing powers or exceptionally bright sources can defeat fixed resolution. Random phases across copies can destroy the joint witness.

The separately resolved one-count line fractions p_k give an age test independent of the matched signs,

    J(0,n) = |Σ p_k R_k^n|².

This follows by taking the squared overlap of the two unnormalised vectors. Multiple distinct populated phases strictly decrease it at count one. Exact recurrences need not be excluded. A common overall phase cannot be detected.

## Resolution and limits

The matched J,F are 0.00042182566 and 0.00020685283. At absolute error 10⁻⁶ per reported mean including calibration, the matched yield ratio is at least 0.9999026 and J/p² at least 0.997532. J−F exceeds 0.00021297. J(0,1) = 0.00040890209 rejects a stopped signal by over 0.0000109 after errors. At 262144 only 1.96% of the matched joint sign remains. The tests use direct emitter propagation and separate number-block contractions. A sampling-only Hoeffding illustration with independent trials and 99% simultaneous coverage for 100 bounded means requires about 1.98 × 10¹³ trials per mean. No such sample was taken.

The [row criterion](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#row-4) calls for a stable excitation. The conditional block purity above is **not a high per-attempt launch probability**. Identical independent sources, controlled reset, isolation, address storage, matching of all input ports, number detection and the canonical calibration remain supplied or declared. The theorem removes tuning in the stated stable class. It gives no independent origin for those choices, no distant localisation and no change of grade.

From the research root, omit `--archive` without the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.selection_free
.venv/bin/python -B -W error -m "$m.compare" --archive
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_compare"
~~~
