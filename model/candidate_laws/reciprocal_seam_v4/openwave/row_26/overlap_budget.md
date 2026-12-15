# Can one set of readings saturate all seven regions?

**Yes. One sign per holder suffices.** Changing C's detector axis and the reference mixture gives exactly 20 equally likely labels at every cut, with common answers on each overlap. Six correlations from the same reports recover every steady mode weight. They also reveal a conflict. Adding the lowest positive mode in place of quiet **lowers** the proposed interior entropy at both neighbours of C. Saturation can hold while the proposed positive source fails.

[Labels, slopes and coefficients](overlap_budget.json) · [Calculation](overlap_budget.py) · [Checks](test_overlap_budget.py) · [Earlier register](cap_budget.md) · [Gravity premises](../GRAVITY.md)

## 2a · One comparison using all trials

Use the [A…G guide](seven_flow.md) from `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Keep one colour 2 among six colours 1, equal charges, fixed exterior at G, matched trials and each holder's continuing writes including waits. These are simulated follow-ups. Use a fresh unprobed copy at each stop, five through eight.

At each site read ± in the basis (|1⟩±eⁱᶿ|2⟩)/√2. Set θ=π/2 at C and zero elsewhere. Call the other six signs the real signs. Mix the [quiet uniform amplitude](guide_entropy.md) with a uniformly placed definite mark, discarding the choice. The quiet probability is r=7/10. Both the detector and the reference are supplied. The minimum below selects them within a restricted class.

On a word of m signs the reference probability is

    2⁻ᵐ [1+(2r/7) Σᵢ<ⱼ cos(θᵢ−θⱼ) σᵢσⱼ].

This follows by summing the marked amplitudes against the product ray. For a full word with k positive real signs the probability is [1+(k−3)²]/320. Keep all 128 words. Use these deterministic summaries of the same copy.

* At B keep ABCF. If A,B,F agree, append the product of D,E,G. Otherwise keep a fixed placeholder. At D use CDEG and interchange the real triples. The product is fair conditional on the inside word because the probability polynomial has degree two.
* At C keep BCD. If B and D differ, append the product of A,F,E. If they agree, inspect pairs AF and EG in that order. Return zero if both pairs match internally. Otherwise return the first sign of the first differing pair. When B and D agree the four matching configurations have weights 10,2,2,2 out of 48. The other two answers are equally frequent by swapping the differing pair.
* At A and F the inside words are AB and BF. Keep B's entire label, treating the other entries as exterior. At E and G do the same with DE and DG using D's label.

Each label has weight 16/320. The exterior multiplicities per inside word are 2 or 1 at B,D, 3 or 2 at C and 6 or 4 at the leaves. The tests check every word, including exact agreement of label partitions on nested cuts. Overlapping holders use literally the same signs. The labels depend on the cut. One universal 20-valued label from which every interior word could be recovered is impossible since together the words recover all 128 answers.

Writing p for a cut's interior histogram and d for its fixed multiplicities, the [finite identity](cap_budget.md) gives H(p)+⟨ln d⟩=ln 20−KL(p ∥ d/20). The actual grouped entropy attains ln 20 too. Both derivatives vanish for all differentiable two-sided changes at this reference. This proves joint stationarity for the selected record terms. Outside reports are grouped by a supplied rule. Keeping every distinguishable exterior word would give a different question.

### Why 20, and why change the detector?

Allow any fixed equatorial axes, 0<r<1 and a common number D of uniform refined labels recovering every inside word at that cut. Each four-sign region has sixteen positive probabilities. The parity product has zero mean and complementary words have equal probability. Each parity therefore takes D/2 labels in equal pairs, so four divides D. D=16 would require four pairwise orthogonal axes in a plane.

At 20, each parity doubles precisely one complementary pair of words. Representatives of the two doubled pairs can be chosen to differ at one site. Thus the three other signs have pair correlations ±1/5, with zero correlations to the fourth. In a plane those three axes must be parallel up to reversal and perpendicular to the fourth. This forces r=7/10. A two-site region using orthogonal axes has uniform probabilities and zero entropy derivative in every direction. To keep every leaf region sensitive, AB and BF must therefore be parallel, and likewise DE and DG. This selects C as the perpendicular axis on both neighbours. Returning to either the old r=1/2 or the old detector with these groupings breaks uniformity.

Appending later records while preserving the original full sign test has a limitation. On this sector each complete sign effect is rank one. Any positive refinement summing to it has the same one-dimensional support, hence each refined effect is a fixed multiple of the original. Such extra outcomes supply only a conditional random split. This statement assumes preservation of the sign probabilities on **all** one-mark inputs and fixed independent apparatus. Preserving just a few slopes would be a weaker demand.

## Six correlations determine the candidate source

For steady preparations the nondegenerate [four-write sweep F](edge_action.md) gives seven mode weights. Use normalization and the six mean sign products AC, AF, BC, BD, BF, CG. Each pair lies inside a measured region. On the real basis I, ReHerm(F), ImHerm(F), … through F³, each pair row at a stop reads 2 Re[eⁱ⁽ᶿʲ⁻ᶿⁱ⁾ ρᵢⱼ] after propagation. The determinants in stop order are

    (−14, 7, −21, 14)/32768.

The exact dyadic check establishes recovery. The [coefficients](overlap_budget.json) yield the mean relative frequency in radians per sweep with numerical error gain below 28 for a uniform absolute error on the six means and exact settings. A separate [six-frequency test](guide_balance.md) on matched copies at eight checks the same prediction. The linear inversion uses no entropy slopes. The frequencies still need physical energy calibration.

Use the earlier X/7,Y/7 changes and two further transfers at five. All are admissible at ±1/32 about this reference. Infer the probability slopes by subtracting the two endpoint histograms and multiplying by 16. Differentiate at the reference. At C the bulk slope is −ln(3/2) times the change in the probability B=D. At B,D it is −ln 2 times the change of unanimity on the corresponding real triple.

| Transfer at five | B and D, each | C |
|---|---:|---:|
| X/7 | −ln(2)/14 | 2 ln(3/2)/7 |
| Y/7 | +ln(2)/14 | 0 |
| Quiet to the first positive mode | −.002498138 | +.08929315 |
| Quiet to the held mixture | +.19064986 | −.01810112 |

The held mixture was selected to test the sign at C. With M=(I−F)(I−iF−F²) take MM†/9. It is normalized, steady and orthogonal to quiet. Its mean frequency is 2.829862875. Re ρ_BD=3/16 instead of 1/7, so the slope is exactly −5 ln(3/2)/112. The first positive mode has frequency .24733994. For that transfer the negative slopes at B,D persist at every stop. The [interval test](test_overlap_budget.py) verifies each is below −.00249. With the ±1/32 endpoints, absolute uncertainty below .00011 on each unanimity probability resolves the sign under exact preparation and calibration.

### A second cut of the same process

After five perform CD and BF then AB. This reads A,B,F at seven and C,D,E,G at six, including F's wait. These events give the same output probabilities as applying W=AB BF CD in operator order. The omitted DE is disjoint from AB. Let P exchange B with D, A with G and F with E. Direct multiplication gives F=(PW)². Thus PW preserves each simple mode up to phase. For every steady input, W gives the reflected distribution, as P fixes C and takes real axes to real axes. The source inverse applies after reflecting the reports. The negative sign at the two neighbours persists. This is an agreement of matched events. No common proper time is inferred.

## 2b · Why the source test still matters

Suppose the measured relative frequencies are energies in one positive unit, with quiet zero, and each nonzero mode contributes a nonnegative spatial profile. A regional stress integral with a nonnegative kernel then gives a nonnegative entropy slope on replacing quiet. The first mode violates this at B and D on both cuts, independently of how far its energy spreads. This tests the same assumptions as [the positive support comparison](guide_support.md). Signed local responses, a changing reference subtraction, another register or additional physical contributions remain open.

**Changing the entropy can move the failure.** The inverse also predicts each regional density operator on this steady family. Use its full entropy, keeping the absence outcome and the one-mark block. At C their reference eigenvalues are 4/7 for absence, 12/35 for the uniform regional direction and 3/70 twice. For a mode with BCD block R, n=tr R and J the sum of all entries of R, the quiet-to-mode derivative is

    ln(40/3)(n−3/7) + ln 8 (3/7−J/3).

The first mode sign problem at the neighbours disappears with this interpretation. At C mode two instead gives a slope between −.06866 and −.06865 on both cuts, with frequency above .79. The same sign exclusion applies. The Shannon entropy of the seven **global** mode weights gives ln(52/3) on every such transfer, irrespective of frequency. That is a different global statistic. Reading a mean energy does not select the regional entropy.

The [fixed-volume comparison](cap_stationarity.md) still requires independently surveyed proper regions and the same area calibration. No geometry, conserved stress or inverse-square pull is inferred from the grouping alone.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.overlap_budget"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_overlap_budget"
~~~
