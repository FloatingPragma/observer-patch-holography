# One ordered source on the five occupied holders

**The same triple experiment works on a path with three independent port directions.** On Level 2, 152 and 153 can reconstruct the exchange score of 291 after six continuing records from the chosen start. The active contacts reconstruct it separately after seven. Changing the question shared by 288 and 290 from sum to difference increases the score by .06846058. The two observers can also [compare directions through this occupied preparation](five_arrival.md). A measured response in three directions leaves the proper length and area scales undetermined.

[Registered chart](five_chart.md) · [Calculated frequencies](five_reference.json) · [Preparation](five_reference.py) · [Replay](test_five_reference.py) · [End protocol](five_ends.md) · [Signed action derivative](five_price.md)

## 2a · What 152 and 153 can test

Use the [charge-balanced inputs and fixed exterior](five_chart.md) of 152–288–291–290–153, numbered 0…4. Level 2, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. These are calculated follow-ups. Supply the preparation, release alignment, detector settings and equivalent copies. Count each holder's continuing records including waits. Use the stop just after the first 34,23. The actual next visits are 12,01,34,23. The order is essential.

Write P for (I−Swap)/2 and T for (I+i Swap)/(1+i). On 288–291–290 measure the ordered score

    q = P₁₂ + 2 T₁₂† P₂₃ T₁₂.

Use the [27 labels](exterior_balance.md) for the A input on one set of trials. On other copies the two outside observers make [their own comparisons](five_ends.md), counting failures. At each of four selected visits, one holder of the active pair compares its colour before and after the turn on fresh copies. Together their repeat rates determine a [signed derivative of the exchange action](five_price.md) at the registered turns. No price or entropy is read from the scheduling index.

Place the [joint pointer](../row_19/shared_pointer.md) on 288 and 290 at the chosen stop or omit it. Pool all answers and run the same comparisons. The dephased control leaves both local alternatives separately distinguishable to the apparatus and removes the difference between the two questions.

| Input | Mean score | Unconditional match at six | Unconditional match at seven |
|---|---:|---:|---:|
| Reference | .575506383 | .034976176 | .039002285 |
| Sum | .825416018 | .034409487 | .037845296 |
| Difference | .893876596 | .034254248 | .037528349 |
| Dephased | .931539422 | .034168845 | .037353984 |

The flag laws give Q = 16−441 Pr(match at six) = 9−216 Pr(match at seven). Absolute error below .000077 per six-count hit rate or .000158 per seven-count hit rate resolves the sign. These are instrument requirements. The agreement with [one Level 4 triple](exterior_balance.md) follows from preparing the same marginal. The two experiments have different active contacts, boundaries, timing and independent detector identities. Neither tested autonomous preparation by repair.

## 1 · A positive periodic preparation on the actual order

On the five-site colour words let R reverse all sites. Put A=T₃₄ T₁₂, B=T₂₃ T₀₁ and U=R A. The four registered visits give BA=U² up to a common phase because only the two disjoint intermediate turns must be interchanged. **R is used to choose the input. No reversal runs in the evolution.** Repeating four visits preserves a mode of U. The reference is required at these stops only. A different starting visit need not work.

On the span of distinct permutations of each word, use the simple mode of L=(U+U†)/2−i(U−U†) near the indicated centre. The last component is the uniform mixture of all 243 colour words. The digits denote three equal-charge colours.

| Word | Centre | Probability, rounded |
|---|---:|---:|
| 00001 | −1.79350 | .066178796 |
| 00012 | .54729 | .289579039 |
| 00012 | 1 | .485588035 |
| 00112 | −1.03550 | .072693919 |
| Uniform | | .085960211 |

Use β=2 ln(2)/3 and the [same target probabilities](ordered_reference.md) for the three pair signs, chirality, alternating sign and total weight. Since U†P₂₃U=P₁₂ the two adjacent expectations agree on each mode. This leaves five equations including normalization. The [384-bit interval calculation](five_reference.py) verifies isolated simple roots, an invertible system and weights above .066 with radii below 10⁻¹⁸. The inputs were chosen for feasibility. Their weights mean the exact solution. Neither a unique five-site reference nor dynamical selection follows.

Apply the [186 common rotations](ordered_reference.md#finite-rotation-settings) on all five sites. For a retained triple the discarded letters agree in bra and ket, leaving the same counts on both sides. The three projector moments therefore suffice even for stock 00112 leaving 112 on the triple. Replacing the last projector by I−V−W can then require the third moment of W, included by the six conditional choices. The resulting triple commutes with every common colour rotation. Its permutation expectations fix it to exp(−βq)/Z. This claim concerns three sites only. For the [transmission experiment](five_arrival.md) additionally pool the nine common shift and phase choices. They preserve this marginal and the pooled pointer comparisons.

The recovered change gives a difference of entropy derivatives **β × .06846058 = .0316355 nats** per unit change of the pointer mixing weight at the reference. The [finite entropy proof](ExteriorBalance.lean) applies to both detectors, with gains 261.988647 and 162.415078. Their different gains demonstrate a dependence on how observers compress their records. Interpreting these derivatives as matter entropy in a surveyed region, or using either gain as a universal area coefficient, requires independent physical evidence.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.five_reference"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_chart" "$p.test_five_reference" "$p.test_five_ends" "$p.test_five_price"
~~~
