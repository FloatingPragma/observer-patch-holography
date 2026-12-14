# What one untouched vacancy reading protects

**An exactly conserving receiver cannot learn the two-line label if it leaves even one holder's vacancy question unchanged.** This includes pulses reaching the other nine holders. If the guide moves to another price band, it retains the quantum information. The calibrated spectrum puts a lower bound on any such transfer.

| Lower bound on transferred stationary duration price | N | P |
|---|---:|---:|
| Per unit probability outside the initial two lines | .897 | 1.108 |
| Forcing a certain contiguous singlet split | .572 | .655 |
| Forcing such a split across the vacancy | .867 | 1.076 |

These are necessary prices conditional on the apparatus below. The earlier [six-holder result](frozen_end.md) rules out *any* transfer on that smaller support. The [subsequent full-sector check](last_price.md) also rules out the more expensive translations on seven through nine holders for these two preparations.

[Vacancy readings](rim_price.json) · [Source](rim_price.py) · [Checks](test_rim_price.py)

## A single local question

Use the same [mobile preparations](../row_14/mobile_charge.md) and [full inventory](slot_floor.md), including the complementary vacancy orders. The ten holders 1557806147 through 1557806862 and parked companion 1557806145 use the Level 202 radius 7,904 wiring, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups on supplied lines, with fixed exterior, parked faces, electric writes and waits. Compare at matching local records immediately before A, B, C or D. Use F from the [stationary comparison](band_cost.md) in radians per four counts at that offset. The parked constant cancels separately in each inventory.

On fresh copies ask any holder if its place is vacant, projector R. Occupancy distinguishes the upper from a vacancy. For the two cheapest simple lines x₁,x₂ read probabilities a,b, then c,d on normalized sums with relative factors 1,i. The magnitude of

    ⟨x₁|R|x₂⟩ = c − (a+b)/2 + i[(a+b)/2 − d]

exceeds .024 on N and .012 on P at all ten holders and four offsets. The checks allow .00002 absolute error per rate, inducing less than .00006 in the complex entry. Further sweeps change only its phase. An incoherent mixture gives zero contrast.

## A transfer must copy the entire spacing

Take a unitary pulse on the full signed inventory of 12,600 colour-singlet directions at fixed composition and a finite independent receiver of arbitrary initial preparation. Include every ancilla in its price G. Require exact commutation with F + G and with R on the whole sector. The latter means the question is preserved on every input, including the adjoint action on coherent alternatives. Agreement on a few initial rates alone would be insufficient.

A receiver matrix element K in the G basis obeys [F,K] = ωK where ω is incoming minus outgoing receiver price. It commutes with R. Thus K†K commutes with F and R. It is diagonal on the two simple lines and its two diagonal entries agree by the nonzero contrast. Consequently K kills both, or maps them with equal norm to prices f₁+ω and f₂+ω. Negative shifts are impossible on this pair. A zero shift acts by a common scalar, applying the same reasoning to K itself.

For positive ω the two new prices must exist simultaneously. Use the [N calibration](steady_floor.md#counting-the-lines-and-numerical-scope), [P calibration](../row_14/mobile_charge.md) and [other vacancy orders](slot_floor.md#checking-the-extra-lines). Below the last column these lists cover every possible price, rounded here for display.

| Guide | Candidate prices starting from the bottom | Cutoff |
|---|---|---:|
| N | 3.00606, 3.06816, 3.39547, 3.64414, 3.85247, 3.90469 | 3.925 |
| P | 3.12396, 3.20491, 3.21883, 3.37269, 3.81330, 3.91694, 3.97544, 4.04765 | 4.233 |

Allow .0004 on each underlying price. For P the source checks all 4,200 symmetric residual ratios r below .001, as in the P calibration. It separately verifies 80r + 10⁻⁸ below .0004 on each of the first seven lines and the eighth and later costs above 4.233 after subtracting that line's own 80r + 10⁻⁸. The other sectors use the earlier residual bounds. For example, the N complementary tail is above 4.019398 − 80 × 747/639000 − 10⁻⁸ > 3.925. For each possible shifted first price within the stated transfer bound, add the original spacing. Even with the interval allowances the result lies below the cutoff and outside every candidate interval.

## What an arbitrary receiver can record

Any two receiver blocks K,L have product K†L with the same commutation rule, now with the difference of shifts. Its compression to the two lines is scalar. Indeed a nonzero compression with nonzero shift would require ±(f₂−f₁), already excluded. This argument covers superpositions of receiver prices. Every output receiver matrix element is therefore independent of the guide label. The same scalar products imply a recovery on the guide alone for a known initial apparatus. Diagonalize the matrix of compressed products of its channel operators. The resulting nonzero operators restrict to scaled isometries with mutually orthogonal ranges. Resolve their ranges and invert each isometry. This is an existence statement with a collective decoder.

For a given input decompose each output arm into shifts. The compressed product vanishes for distinct shifts. Their image vectors are orthogonal even if a price coincides. The same holds when inserting F between the vectors. Equal shifts combine into a scaled isometry. Hence the guide mean rises by the probability-weighted sum of the shifts and the receiver pays exactly the same amount. This statement uses the whole ensemble, with no postselection.

Let q be the remaining two-line weight. On separate copies compare to a uniformly chosen low line by [whole-copy exchange](band_cost.md#can-an-outside-memory-know-whether-a-split-occurred). The even frequency is 1/2 + q/4. The cost is at least the first table row times 1−q. A certain [split](singlet_cuts.md) has q at most .362 on N or .408 on P by the adjoint projection bound. Requiring the gap lowers those ceilings to .033 and .028. Free evolution preserves q. A lone positive answer in a terminal split test does not imply a certain split before that measurement.

## Controls and limits

A control with prices 0,1,3,4 and the same plus projection on both pairs swaps the flag for a receiver quantum of price 3, preserving the question exactly. It transfers the full pair without revealing the internal label. The [whole-guide control](frozen_end.md#a-reversible-transfer-that-reaches-the-whole-guide) can also transfer the actual v4 stationary price by reaching every holder. The [local active exchange](matched_receiver.md) matches a different price and need not obey this bound.

No mechanical escape, source for the receiver, cost of building the apparatus or individual rest mass follows. Approximate conservation, an initially correlated apparatus or a sequence whose net action changes every vacancy question would require a separate comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_rim_price"
.venv/bin/python -B -W error -m "$p.rim_price"
~~~
