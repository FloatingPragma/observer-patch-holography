# How far back must observers look to recover local energy and pressure?

**Using only pair marginals from separately stopped copies, 290 and 481 must look back two visits when A is next and three when B is next.** Adjacent matches at just two selected stops suffice for the ordered energy score on arbitrary launches. An extra present match suffices for the bend pressure at B. Even all fifteen pairs at every more recent stop can miss both. A controlled perturbation produces equal and opposite local entropy slopes while these pair records agree exactly.

[Stopped comparisons](past_price.json) · [Replay](past_price.py) · [Independent checks](test_past_price.py) · [Finite proof of the decoder and errors](PastPrice.lean) · [Active comparison at a single stop](overlap_pressure.md)

## 2a · Compare the records

Use the Level 4 guide 288–291–290–481–483–480 numbered 0…5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep equal charges and a fixed exterior. A serves 12 and 34. B serves 01,23,45. Count continuing local records including waits. These are calculated follow-ups with matched preparations, supplied alignment and a prescribed release. No origin supplies a universal time.

On each copy let the two selected holders compare their letters in a common basis drawn from the [four settings](one_visit.md). Give every outcome its full weight. End the trial at that comparison. A match probability c gives odd rate p=1−2c. Write pᵢⱼ(k) for the rate k visits **before** the requested stop. Compare that prediction to the [ordered score](survey_kernel.md) and [pressure](overlap_pressure.md) on independent copies at the target. Each participant can combine the records after they have been exchanged.

For 290 read the following two sums. Use the one for the matching that would be next at the requested stop. For 481 replace each index j by 5−j.

    q₂(A) = 2p₀₁(2) + p₁₂(2) − p₀₁(0) + p₂₃(0)
    q₂(B) = 2p₄₅(3) + p₃₄(3) − p₄₅(1) + p₂₃(1) − p₃₄(1) + p₁₂(1)
    T₂    = q₂ − p₁₂(0) − p₂₃(0).

For B use p₁₂(0)=p₁₂(1). Absolute errors ε per odd rate cost at most 5ε for either A reading and 7ε for either B reading. Double these bounds for two-arm contrasts. The ages give the earliest required record relative to the target. Delivery of the comparisons can occur later. For q alone both lists of queried stops span two visits.

## 1 · Derivation from the exchange action

At a waiting end the score is twice the adjacent odd rate. Across a link inactive during the visit, [the ordered exchange](stress_balance.md) gives q′ of the receiving holder equal to q of the sending holder plus the receiver's active price less the sender's. A wait costs zero. Active turns preserve their own odd rates. For the A reading start with waiting 288, two visits back. Follow the change through 291 to 290. For B start with waiting 480 three visits back and go through 483 and 481. This gives the sums above. The [Lean file](PastPrice.lean) checks this implication and error propagation. The tests also compare the two full 729-dimensional operators for each sum. All these checks use unmeasured propagation between release and the chosen terminal comparison.

## 2a · Why earlier records are indispensable

Number four consecutive stops 0,1,2,3 with B,A,B,A next. Add the preceding A, called −1, and the following B, called 4, as controls. Perturb the [periodic survey preparation](survey_kernel.md) at count 2 by t W/(33 × 729) with |t|≤1/400, using the construction below. The following entries are exact slopes per t **in units of 4/99**. The six scores sum to a constant.

| Count | q₀ | q₁ | q₂ | q₃ | q₄ | q₅ | p₀₁ | p₄₅ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| −1 | −1 | 0 | 0 | 0 | 0 | +1 | −½ | +½ |
| 0 | 0 | −1 | 0 | 0 | +1 | 0 | 0 | 0 |
| 1 | 0 | 0 | −1 | +1 | 0 | 0 | 0 | 0 |
| 2 | 0 | 0 | +1 | −1 | 0 | 0 | 0 | 0 |
| 3 | 0 | +1 | 0 | 0 | −1 | 0 | 0 | 0 |
| 4 | +1 | 0 | 0 | 0 | 0 | −1 | +½ | −½ |

At 0 through 3 **all fifteen two-holder density differences vanish entry by entry**. The check traces the exact dyadic perturbation over each complementary set of four colours. Thus any separate comparison on any pair at any of those stops has the same probability law. Even the entire six-letter histogram in a common basis agrees at 1 and 2. The latter follows from its zero diagonal and invariance under common rotation.

At counts 1 and 2 each central T changes by precisely the corresponding q change. A decoder restricted to pair marginals of ages 0…1 at 1, or 0…2 at 2, fails on one arm even with perfect precision and arbitrary processing. The earlier pair comparison on 01 at −1 resolves it. The two arms t=±1/400 differ there by 1/19800 in match probability. Error below 1/39600 per arm resolves that sign. These are probability requirements. No number of instrument trials has been assumed.

**A positive control at the same stop.** In the local triple order let D=i(S₂₃ S₁₂−S₁₂ S₂₃)/2 with S a swap. At both central stops the reduced perturbation per t is D/297 on 123 and −D/297 on 432. A and B use opposite signs for the ordered correction. The [coherent pressure meter](pressure_algebra.md) gives an unchanged first pair probability. Its subsequent triple difference h′−l′ separates the arms by √(2/3)/9900 ≈ .00016495. Thus the distinction is accessible with an additional three-holder comparison.

### How to prepare the change

For a six-letter word w let (Pπ f)(w)=f(w[π]). Let F reverse the six places. With Herm(M)=(M+M†)/2 define

    V = Herm(8i P013542 + 9i P034215 + 8 P013524 + 8 P231045)
    G = (V − FVF)/2
    W = (G − A conjugate(G) A†)/2.

Reversal gives zero trace and the triangle inequality gives ‖W‖≤33. The reference contains a uniform component above .0025. Draw probability mass |t| of the entire ensemble from the uniform component and replace it with (I+sign(t)W/33)/729. To begin before count −1 use the inverse of the intervening A,B,A product on the prepared input. Only forward turns follow release.

An explicit preparation chooses a permutation with weights (8,9,8,8)/33 and phase c=i,i,1,1 respectively. Draw a uniform word w and fair bits a,r. Put z=sign(t)(−1)^(a+r)c, conjugating c if a=1. On a supplied coherent path try (I+zPπ)/2 and accept the success port. Apply reversal if r=1, then A if a=1. The attempted comparison involves two words differing in at most four entries. The two values of r give a pooled success rate of 1/2. Redraw all settings on failure and account for all preparation attempts separately. The tests sum all 729 words and all settings, including fixed words. Only the phase choices implement conjugation. The coherent path, cost and selection of this input are supplied apparatus. No detector trial is discarded.

In the [receipt](past_price.json) divide the signed odd and interior score numerators by 33 × 729 to obtain derivatives. Each label table records 123 and 432, each in order −1/400,0,+1/400, in units of 10⁻¹¹.

## 2b · A bound for the fixed-volume test

The moving perturbation changes the prepared reference. The numerical β uses the [mean survey](survey_kernel.md). Interpreting it on the [joint chart](../row_27/joint_bend.md) would require an independent derivation. On the calibrated 27-label register the entropy change is exactly

    ΔS = β Δq − D(p_t ∥ p₀),      β ≈ 1.208833245,

where p here denotes the label distribution and D its relative entropy. At counts 1 and 2 the two central slopes are opposite, of magnitude **4β/99 ≈ .04884175** nats per t. Summing the two centres would miss this test.

Suppose the proposed region, its boundary and its volume restoration depend only on the four stops’ pair marginals on launches with no intermediate probe, with fixed calibrations. Then every assigned area stays unchanged. If these are the relevant fixed-volume variations, this is the interior register and there is no additional changing edge term, the [stationarity error](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1154-L1181) on the decreasing centre satisfies

    |ΔS + η ΔA| ≥ (4β/99)|t| + D(p_t ∥ p₀).

At t=1/400 this exceeds .0001221 nats. With allowed area drift δA and other corrections δS subtract η|δA|+|δS| from the bound. Equivalently exact first-order stationarity would require opposite area slopes of magnitude 4β/(99η) at a fixed positive coupling η. These provide a target for an **independent** geometric comparison. Using the decoder itself to define the area would insert the equality being tested.

The obstruction covers pair marginals obtained from separate stopped copies. The [same-copy comparison](../row_27/history_bearing.md) detects the contrast in one visit. [Three separate letters](three_bases.md) detect it immediately. The [finite bound on a pooled comparison](match_bound.md) tests which choices of detector can produce stationarity. The [pressure meter](pressure_algebra.md) uses a different instrument. The physical area and volume, selection of the entropy register, common stress and coupling remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.past_price"
.venv/bin/python -B -m pytest -q --pyargs "$p.test_past_price"
~~~
