# How many active prices recover the middle score?

**Seven visits suffice and the first six active odd rates can be identical for two scores a full unit apart.** The comparison uses four of the seven active prices and retains the other three visits in the evolution. It applies to arbitrary inputs of the five three-colour registers.

[Five live holders](five_chart.md) · [Ordered reference](five_reference.md) · [Full operator and calibration checks](test_five_price.py)

## 2a · What the observers record

Use 152–288–291–290–153 in that order, numbered 0 through 4. Level 2, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. These are simulated follow-ups with the [fixed exterior](five_chart.md) and fields 1,2,3,4 along the path. The registered priority gives 34,23,12,01 repeatedly. Just after 23 start the comparison below at t=0. Each holder counts continuing records including waits. To supply a chosen input at this stop, prepare its inverse image through the first two visits before release.

Read an odd rate p on the active link at the start of a visit. On fresh matched copies the first holder measures its colour immediately before and after that visit in the same basis. Choose uniformly among the [four bases](one_visit.md) and pool the repeat frequency r. Earlier visits are undisturbed. For a turn of angle g, the repeat rate is 1−sin²(g)(1+p)/2. The incoming common-basis equality probability is (1−p)/2 and the turn changes the measured answer with probability sin²(g) on unequal letters. At the registered angle p=3−4r.

Two controls use a single colour 2 among four copies of colour 1. The table gives p and the coefficient of that p in the score.

| Input or coefficient | 12 at 0 | 01 at 1 | 34 at 2 | 23 at 3 | 12 at 4 | 01 at 5 | 34 at 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Marker at 290 | 0 | 0 | 1/2 | 1/4 | 1/8 | 1/16 | 5/8 |
| Marker at 153 | 0 | 0 | 1/2 | 1/4 | 1/8 | 1/16 | 1/8 |
| Coefficient | 1 | 0 | −1 | 1 | 0 | 0 | 2 |

The ordered score on 123, centred at 291, is

    q = p₁₂(0) − p₃₄(2) + p₂₃(3) + 2p₃₄(6).

It gives 1 and 0 respectively. No function of the first six active odd rates can recover q on both inputs. This bound concerns one mean rate per visit starting at this stop. The [end detector](five_ends.md) uses prepared tags and joint records and recovers q in six visits. The last active price is at t=6 and its repeat detector finishes at t=7. Absolute errors ε on the repeat means give at most 20ε on q and 40ε on the contrast at the registered turn. Taking ε below 1/40 resolves its sign.

## 1 · Why the order works

Write P=(I−Swap)/2 and T=(I+i Swap)/(1+i) on each link. Define A=T₁₂T₃₄ and B=T₀₁T₂₃. At the end of the first four visits the product is BA because 01 and 34 commute. The intervening records retain their actual times. Pull the measured projectors back to the initial stop. P₃₄(2)=P₃₄ and P₂₃(3)=A†P₂₃A. The final 12 and 01 commute with P₃₄, so

    P₃₄(6) = A† T₂₃† P₃₄ T₂₃ A.

Expanding the half exchanges, the two orders of three adjacent swaps exchange the same outer pair. Consequently

    2 T₂₃† P₃₄ T₂₃ = 2 T₃₄ P₂₃ T₃₄† + P₃₄ − P₂₃.

Conjugate through A and substitute. This leaves exactly P₁₂+2T₁₂†P₂₃T₁₂, the [ordered triple score](five_reference.md). The test checks this equality on all 243 columns with exact dyadic arithmetic. Spectators can be correlated with these registers.

The same signed comparison is an action derivative. Write U(s) for the seven successive [registered exponentials](../../SPEC.md#the-local-comparison) with the exposure on visit t multiplied by 1+s wₜ for its listed coefficient wₜ. Each factor stays positive near s=0. At the native point the product rule for iU†∂ₛU sums the active generators pulled back through their unperturbed prefixes, weighted by wₜ. With the held exterior dropped this is

    3 × (1²+2²+3²+4²)/108 + 2g q = 5/6 + 2g q.

The common electric term cancels between preparations. The test independently checks both values using the registered solver's total active price divided by six. This derivative uses a specified interpolation. The ordinary repeat experiment requires only the native visits. The signed sum differs from a net switch payment.

## Independent angular calibration

On separate copies calibrate each of 12,23,34 using two changes in squared electric cut and predict a third. Use only the selected link as active. The calibration prepares its own exterior. Read the following strings of stocks along the path in the indicated direction. Stock 1 has charge one in thirds, 5 has charge −3 and 0 is vacant. Set the fields in path order to cumulative charge and all off-path fields to zero. Every string balances.

| Link | Path | First two strings | Held string | Squared-cut changes |
|---|---|---|---|---|
| 12 | 01234 | 11015, 51011 | 01511 | −3, 5, 8 |
| 23 | 43210 | 11015, 51011 | 01511 | −3, 5, 8 |
| 34 | 43210 | 10115, 51110 | 50111 | −1, −8, −9 |

Measure the order flip probability F and, on another copy, the sign X of the full exchange including its electric write. This assumes the sign apparatus. With d the change in squared cut and χ the electric coefficient, the [two-detuning inversion](../row_23/turn_scale.md) uses

    X = d (χ/g) F,   h(d) = √(1+d²(χ/g)²/4),   F = sin²[g h(d)]/h(d)².

The first two flips are .499966446 and .499906798 on either interior link, and .499996272 and .499761431 on 34. The respective first sign means are −.017682696 and −.005894584. At absolute error 10⁻⁸ per calculated input and positive g ≤ 400π the angle difference between the two detunings is too small for a different fold. The test propagates the bounds, giving .78539815 < g < .78539818 on every link and predicting the held flips .499761431 and .499698076. Scaling both rates by five preserves every equal-colour gate but misses the second detuned probability by more than .001.

The rate transfer assumes the same coefficients across stocks and the same contact exposure as in the calibrated visit. These are precision requirements on computed probabilities. The calculation supplies no elapsed seconds. An independent geometric comparison is still needed to relate the signed action direction to a change in proper clock readings or strain.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_price"
~~~
