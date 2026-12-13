# What pays for motion of the released ten?

**At the same point in the four-count cycle, the electric part rises and the total contact price falls for every prepared superposition tested here.** A change of weights cannot fix this. Even allowing a different quadratic price on every link and every Hermitian permutation comparison on three consecutive holders, the only conserved sum in this class is constant on the tested inventory.

The conclusion concerns the [twelve-holder release](escape.md) and one precisely specified class of comparison. It does not exclude a larger interaction, a signal comparing whole sweeps, a contribution from the apparatus or a different derivation of energy. Nothing here changes the registered law.

[Predicted comparisons](work.json) · [Calculation](work.py) · [Independent checks](test_work.py) · [Switching convention](../../SPEC.md#switching-contacts) · [Return action](memory.md) · [Row 15](../row_15/README.md)

## Keep the same observer, preparation and clock

Use the six [signed launch columns](escape.md#one-launch-and-one-release) on the same holders from 1557806156 to 1557806862, with the same moving companion and both end vacancies. The release is `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The geometry is archival. The following readings are simulated. On separate copies at local counts 0, 12 and 20, just before the same set of contacts A = (8,4,0) would act, compare

    D = Σ Fᵢ² / 108,     Xᵢ = (π/4)(I − Sᵢ),     H_A = D + X₈ + X₄ + X₀.

Fᵢ is the signed prefix reading in thirds. Sᵢ exchanges the two stocks and updates that link. The exchange contribution is π/2 times the measured odd probability. This sign comparison must retain coherence across the exchange. Ask it on different copies from the sharp electric questions. Prices are in phase units. Multiplication by six gives the specified bridge work units.

Within a visit the generator commutes with its own exponential, so its mean does not change. Telescope over all visits, including the last change back to A. The sum of changes at switches is exactly the measured final H_A minus the initial H_A. The last switch alone adds X₈ + X₄ + X₀ − X₅, compared at one and the same stop on fresh copies.

| Count | D gain | Loss of H_A | Last switch gain |
|---:|---:|---:|---:|
| 12 | .10933 to .34441 | .57913 to .95423 | 1.78956 to 2.15269 |
| 20 | .14723 to .42232 | .37338 to .65626 | 2.07517 to 2.49830 |

These are separate extrema of the three measured quantities, rounded. A loss is positive when the final price is smaller. In particular, a positive last contribution does not establish balanced work over a cycle. Each constant per-stock price drops out. No outgoing radiation was measured in this isolated comparison.

[An independent work receiver](../row_15/receiver.md) would also have to preserve the measured guide coherence. [A stronger test](../row_15/prices.md) allows arbitrary common work at each stop.

## Test all weights together

Use the six basis launches and the thirty pair launches of [the local reader](reader.md), with the companion mobile throughout. Compare the change from zero to each of the two stops, keeping all outcomes. The receipt orders the 63 real columns as follows, with increasing left index in each set.

| Number | Reading |
|---:|---|
| 11 | Fᵢ²/108 |
| 11 | Xᵢ |
| 10 | Im ⟨Sᵢ₊₁ Sᵢ⟩ |
| 10 | Re ⟨Sᵢ₊₁ Sᵢ⟩ |
| 10 | ⟨Sᵢ₊₁ Sᵢ Sᵢ₊₁⟩ |
| 11 | Fᵢ |

For a word W of exchanges use arms I and W with controlled relative phase. The difference of the two output probabilities gives Re ⟨W⟩ or Im ⟨W⟩ with the appropriate quarter turn. These are terminal comparisons with the electric writes included. They assume the calibrated controlled operations. None is inserted during release.

Why does this cover arbitrary permutation words on a consecutive triple? On the open path with fixed exterior every stock order determines its unique electric writes. The adjacent exchanges are involutions and satisfy the braid relation including those writes. All products reduce to the identity, the three transpositions and the two inverse cycles. A Hermitian combination needs the three transpositions and the two real quadratures of one cycle besides a constant. Shared neighbouring transpositions count only once. The electric part allows a separate constant, linear and quadratic coefficient on each link. The constant terms and conserved inventories play no role in a change.

Let M be the 72 × 63 matrix of these changes. A conserved linear sum with fixed real coefficients c must obey M c = 0. For the rounded bank the smallest singular value is about .00012748. More directly, a rational approximate left inverse R passes

    ‖I − RM‖∞ < .001,       ‖R‖∞ ≤ 40000,

where the norm is the maximum absolute row sum. The [verifier](reader.py) checks both inequalities with integer products on the displayed decimals. An absolute error of 10⁻⁸ per **change** raises the residual bound to at most .001 + 40000 × 63 × 10⁻⁸ < 1. This proves c = 0 on that tolerance. The first 52 columns still pass with error 10⁻⁷. The first 32, including the adjacent order correction used in the [smaller conserved comparison](../../SPEC.md#switching-contacts), pass at 10⁻⁶ together and at 10⁻⁸ on either delay separately. The six sharp launches alone could supply only twelve scalar constraints. The calibrated interference inputs matter.

The three signs in the table require much less precision. Polarize each set of 36 means and apply the integer principal-minor test after a linear rescaling. At 12 the lower bounds are .100, .570 and 1.780. At 20 they are .140, .370 and 2.070. A total error ε per mean, including calibration and rounding, costs less than 16ε on each of these bounds by the [same row-sum argument](escape.md#how-36-binary-frequencies-suffice). These certificates concern the tabulated predictions with stated tolerances. No certified floating-point propagation or finite sampling precision is assumed.

## A nonconstant comparison that does survive

Let U be one sweep in the stated order. With the [same-stock reference convention](memory.md#compare-amplitudes-at-the-holders), ask for the minus probability between an input and one more sweep,

    C = (2I − U − U†)/4.

At any later complete sweep its mean agrees because U† C U = C. The first [return block](escape.json) gives .507793 on N with minority A and .574878 on P with minority C. A repeatable coherent delay and calibrated comparison phase are required. Thus at least one measurable, nonconstant conserved comparison lies outside the additive class above. Its value is a bounded function of quasiphase. A change of the reference shifts that function. It neither assigns an absolute rest cost nor establishes a local conserved stress.

There is also a direct distinction that does not depend on the conditioning of the 63-column fit. Use x± = (N with minority A ± P with minority A)/√2. For any two contributing words across these classes, each of the three disjoint triples differs in at least one weak stock, and the companion differs too. Thus **any term changing at most three stock positions**, even with diagonal electric factors, has zero cross matrix element at launch. The two inputs have exactly the same mean for all such terms.

The complete sweep can distinguish them. Its two imaginary plus probabilities are .423550 and .417002 in the stated phase convention. Even without that convention, compare independent copies at ages n and n+1 sweeps. The plus probability of exchanging the complete copies, including the link records, is (1 + |⟨x|V†UV|x⟩|²)/2 for a pure launch x. This gives .511822 and .513955 at **every** n. This last reading is a two-copy probability. It is nonlinear in a single-copy mixture. The required coherent apparatus is stronger than that for sharp local reports. This distinction excludes representing the complete delay comparison by a sum of three-position terms. It does not exclude other conserved comparisons.

The exclusion allows products of electric and exchange readings, nonlinear functions beyond the tested class, larger supports and history dependence. A finite comparison cannot select between all these possibilities. Before proposing a new term, demand a separate prediction for a moving preparation and a stationary one with the same reference. The [two-upper control](../rest_reference/pair_inertia.md) shows why measuring only a recoil curvature can fail.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work"
~~~

Add `--mounted` to verify the external source. The tests include a broken bank, dependent columns, both interference quadratures, the braid relation and recomputation of total losses from the elementwise changes.
