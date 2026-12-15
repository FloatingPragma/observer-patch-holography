# One routed sign measures the ordered action slope

**290 and 481 can distinguish launches whose fifteen ordinary pair readings all agree.** One forward turn between the outside colours of each triple, followed by a sign reading on its active pair, suffices. At the alternating determinant preparation the entropy derivative of this binary record predicts the derivative of the ordered score for every two-sided smooth perturbation. An extra sign gives the exact finite correction.

[Predicted records](ordered_sign.json) · [Calculation](ordered_sign.py) · [Independent checks](test_ordered_sign.py)

## 2a · What the holders compare

Use the [Level 4 guide](six_radii.md) of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Holders 288, 291, 290, 481, 483, 480 have indices 0 through 5. Keep the same exterior and lower charges at 401 and 494. A serves 12 and 34. B serves 01, 23, 45. Each holder counts its continuing records including waits.

Supply six equal-charge colours in a product w of normalized antisymmetric determinants on 024 and 135. Each determinant uses colours 1, 2, 3 once in the signed sum over orders. This is a simulated follow-up with a new preparation. A first and B first specify separate launches at the indicated visit. If an earlier visit is required, supply the corresponding inverse image as the initial preparation. All visits run forward. Initial alignment, preparation, routing and detection are supplied. Keep every outcome and use fresh copies for each incompatible reading.

For pair ij let S exchange the colours, P=(I−S)/2 select odd and T=(I+iS)/(1+i) be the native turn. A supplied balanced control of the whole exchange, measured in the sum and difference basis, records even or odd. On a common SU(3) singlet one can also infer the odd probability from ordinary colour records in a common basis. The pair is uniform within each symmetry sector. Three of the six even labels are equal colours and no odd label is, so Pr(odd)=1−2 Pr(equal). The raw equality bit has its own entropy. Below H refers to the sign.

On 123 let P be the active odd projector, Q the other adjacent odd projector and R the outside odd projector on 13. Thus P is on 12 for A first and on 23 for B first. On 234 use the reflected prescription. To read the routed probability p on 123, perform a whole 12 exchange, one 23 turn and a whole 12 exchange. Read P on the resulting colours. This realizes the outside turn Tᵣ=S₁₂T₂₃S₁₂ before the test. To read r, use just the first exchange and record **even** on 23. Keep the analyser operations separate from the live visits used to price the action.

## 1 · Where the ordering enters

For the [ordered score](pair_extension.md) write C=P+Q+R. The identity on every three-colour column is

    q = P + 2Tₚ† Q Tₚ = C − 2i[Q,P] = R + 2Tᵣ† P Tᵣ.

Conjugating either adjacent swap by the other gives the outside swap. C commutes with all three, so [Q,P]=[P,R]. Expanding the turns gives the identity, also with correlated spectators. It works at every interior holder with these roles. In expectations it gives

    ⟨q⟩ = 1 − r + 2p.

At w every opposite-parity pair is uniform on nine labels. Every same-parity pair is odd with certainty. Tᵣ then changes only a phase, so p₀=1/3, r₀=0 and ⟨q⟩₀=5/3. For any physical preparation differentiable on both sides of w, r′=0 by nonnegativity. The sign entropy H and the mean unresolved log dimension d in nats obey

    H = −p ln p − (1−p) ln(1−p),      d = p ln 3 + (1−p) ln 6,
    ΔH = (ln 2)/2 (Δ⟨q⟩ + r) − KL(Ber(p) ‖ Ber(1/3)),
    H′ = (ln 2)/2 ⟨q⟩′ = −d′.

Here H+d=ln 9−KL exactly. On the singlet it is the full pair entropy after routing. One must count the sector multiplicities only once.

### Independent price from live releases

Leave the analyser out. On fresh copies keep all contacts live until the chosen stop, then compare ordinary colours immediately before that visit. Convert the equal rates to odds as above. Sum with the [signed exposure coefficients](price_profile.md#can-the-same-visits-resolve-each-triple-separately) in ascending active-link order.

| 290 | Visit 0 | Visit 1 | Visit 2 | Visit 3 |
|---|---|---|---|---|
| A first | (1,−1) | (0,1,−1) | (0,1) | (0,0,2) |
| B first | (−1,1,0) | (1,0) | (2,0,0) | unused |

For 481 reverse each tuple. The sum equals ⟨q⟩. In the interpolation T(s)=exp(−iπsP/2), these coefficients are exposure derivatives at s=1 on each visit. With the electric phase fixed, the expectation of the corresponding generator is D=(π/2)⟨q⟩. Thus **H′=(ln 2)/π D′**. The primes change the preparation, independently of the signed exposure derivative defining D. For a single bare contact with price (π/2)Pr(odd) and baseline odd rate 1/3, its own sign entropy instead has conversion 2 ln 2/π.

The receipt stores probabilities times 10¹². The two sign rows are 290 and 481. Each row gives plain odd, routed odd and outside even. The price and routed formula agree within 10⁻¹¹ after rounding. A common absolute error ε per raw probability allows 3ε in the routed formula and 14ε or 10ε in the live comparison for A or B respectively.

## 2a · A control that loses the signal

Prepare exp(−itP₁₂)w at t=0 and t=±2 atan(1/8). The two nonzero launches are complex conjugates. Each ordinary pair marginal is fixed by a real swap mean and common rotation invariance, so all fifteen agree across signs of t. Yet the live score of 290 is 5/3 ± (2/3) sin t with plus for A and minus for B. For example C on 123 has constant mean 5/3 under this preparation. The derivative of the mean Q under P₁₂ is half the commutator contribution to q. For A first, ⟨Q⟩=1/3+(2/3)sin²(t/2) by swapping 12 in the real reference. Interchanging the active roles reverses the commutator.

| Holder and start | 195p at −, + | 195⟨q⟩ at −, + |
|---|---:|---:|
| 290 A | 50, 82 | 293, 357 |
| 290 B | 82, 50 | 357, 293 |
| 481 A | 58, 74 | 309, 341 |
| 481 B | 74, 58 | 341, 309 |

Here 195r=2 throughout. The [independent singlet basis](../row_13/escape.py) gives the same ordered price at 290. Omitting the route loses both contrasts.

**One-sided failure.** Replace w by S₁₂w with probability ε≥0, forgetting that choice. In the swapped component both centres at both starts retain ⟨q⟩=5/3 while p=r=2/3. Thus H′=(ln 2)/3 despite zero price slope. In general a right derivative only guarantees H′≥(ln 2)/2 ⟨q⟩′.

No fixed binary effect with p₀=1/3 can give p′=⟨q⟩′/2 for mixtures toward every singlet. It would have to assign (⟨q⟩−1)/2 to each alternative. The lowest singlet score is (3−√3)/2, below one. Indeed a triple in the mixed permutation sector has C=3/2 and its opposite three-cycles have eigenvalues exp(±2πi/3), giving commutator shifts ±√3/2. The two triple octets can couple to a singlet, and the independent five-dimensional calculation checks this minimum. The extra r reading avoids the negative probability.

## 2a · An independent test on complete half-guide readings

Switch to the [balanced preparation](three_balance.md) on 012 and 345. Its uniform product branch includes the normalized product v of determinants on these two halves with probability (5/17)/10=1/34. On just this branch supply exp(−itP₂₃)v, leaving the choice unread. Keep all other branches unchanged. Inspect the launch before A or before B on independent copies. The pulse is part of the preparation.

**Neither half can distinguish +t from −t at launch, even with all its colours available.** Up to a phase the branch is cos(t/2)v+i sin(t/2)S₂₃v. Tracing the other half gives a local channel on the endpoint of the retained triple. Its two terms are identity with weight cos²(t/2) and replacement by I/3 with weight sin²(t/2). The cross term vanishes because the arriving endpoint is maximally mixed and initially independent of the retained half. Even across the split all fifteen individual pair rates agree between signs by complex conjugation.

The ordered scores use a comparison across the split. On v(t), the sum C for 123 stays 5/3 since it commutes with P₂₃. The probability of odd on 12 is 1−(2/3)sin²(t/2). For A first the commutator in q is minus twice the derivative of this probability. Reflection gives the same result on 234. Thus on the changed branch

    ⟨q₂⟩ = ⟨q₃⟩ = 5/3 + (2/3)sin t    for A first,
                       5/3 − (2/3)sin t    for B first.

At t=±2 atan(1/8) the [exact check](test_ordered_sign.py) compares both complete half marginals and calculates both scores from ordinary equal-colour records along the live visits. The plus-minus difference per centre in the **full** mixture is +32/3315 for A first and −32/3315 for B first. Absolute error .0003 per equality suffices even allowing 28 times that error for the A difference.

At zero the two central score slopes are each +1/51 or each −1/51. All other sites use only one half and have zero slope. Both half entropy slopes vanish. On these nonsteady variations a fixed weighted sum of the site means on 012 with nonzero weight at 290 therefore fails to reproduce the logical entropy slope. The corresponding result on 345 uses 481. The [held pressure control](held_pressure.md) tests the converse on sweep-steady variations, where the site means stay fixed while logical entropy changes. Together they distinguish the two proposed readings in the common-stress test G2. These tests leave open a different regional generator, a changing region, or a restriction to preparations invariant under both visits separately.

## 2b · What remains to be measured

The routed sign cancellation holds at the alternating product w. In its live records even the next active odd probabilities can differ from 1/3. Persistence through free evolution needs a separate test. The dimension term counts unresolved labels. Interpreting it as geometric area at fixed proper volume requires an independent calibration. The signed exchange derivative likewise needs a measured clock or strain response to identify physical stress. These records alone supply neither geometric premise.

Run from the RER root with the project environment.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.ordered_sign"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_ordered_sign"
```
