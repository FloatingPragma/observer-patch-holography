# Predicting every triple response from one pair calibration

**The same six observers can compare entropy and the local score even when all three colours participate.** Measure one pair on a reference prepared to maximize triple entropy at the observed mean. This fixes the conversion on every overlapping triple. The earlier three-colour failure now gives exactly ln 2 nats of slope. The conversion depends on the size of the register. A fourth holder exposes a sharp limit of this rule.

[Calculation](joint_regions.py) · [Recorded probabilities](joint_regions.json) · [Independent checks](test_joint_regions.py) · [Single-scale obstruction](joint_clock.md) · [Measured source](pair_extension.md) · [A shared record](../row_19/shared_pointer.md)

## 2a · Compare the same registers

Use the [Level 4 six-holder release](six_radii.md) with seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. Hold the exterior fixed. Number 288–291–290–481–483–480 from 0. At A compare 12,34 and at B compare 01,23,45. Count each continuing record including waits. All three colours have the same electric contribution. Keep it fixed. Supply the reference, synchronized preparations, common bases and terminal instruments. Use separate trials for incompatible readings.

For any two holders let P be the odd projector (I−Swap)/2. The shared four-basis test gives its probability p = 1−2 Pr(equal colours). For any triple let C be the sum of its three pair projectors. The [two orders](joint_clock.md#1--the-pair-predicts-the-triple) on identical fresh copies give this operator at the centre. C has eigenvalues 0, 3/2, 3 on the symmetric, mixed and alternating sectors, with ranks 10,16,1. At a moving stop the actual ordered score includes a commutator. Order averaging alone drops it.

Measure the entropy H of all 9 or 27 resolved outcomes in a basis that distinguishes the sectors. The complete labels within a sector have equal probabilities at our reference. Verify this calibration before using sector sums for **first derivatives**. [Local yes/no tests](pair_triple.md#local-terminal-measurements) recover those sums. Coherences and nonuniform populations away from the reference need not vanish. The derivative is with respect to a preparation change at the reference. It is not a finite difference of entropies at an arbitrary pair of endpoints.

## What one pair predicts

Suppose all three pairs have the same measured p with 0 < p < 1/3. Ask whether the triple list maximizes H subject to mean 3p for C. The maximizing probabilities per resolved label are proportional to 1, q, q². Indeed, for any list b at that mean, its entropy deficit from this list is their relative entropy. Normalizing and taking the mean gives

    Z = 10 + 16q + q²,       p = (8q+q²)/Z.
    s = ln[(1−p)/(2p)],     β = −(2/3) ln q.
    δH₂ = s δ⟨P⟩,           δH₃ = β δ⟨C⟩.

The polynomial (1−p)q²+(8−16p)q−10p increases through exactly one zero on (0,1). Maximization also makes each pair uniform within each sign for our construction. No triple data enter the inversion. The pair gap s calibrates the relative exchange phase with modular step magnitude π/(2s) at the fixed reference. The change of register from a pair to a triple changes the coefficient. The [previous impossibility](joint_clock.md) of one strictly positive coefficient still holds.

At the benchmark q=1/2 the common pair reports p=17/73, hence s=.498991166 and β=.462098120. These are computed from the supplied reference. They are not independent predictions of the repair law. Differentiating with respect to p gives |ds/dp| < 5.7 and |dβ/dp| < 4.9 for .232 ≤ p ≤ .234. A measured p with error .0001 staying in this band would contribute less than .00049 to the triple coefficient error. The independent triple frequencies would need their own precision budget.

| Register | Total probabilities by sector, in increasing score order |
|---|---|
| Pair | (56,17) / 73 |
| Triple | (40,32,1) / 73 |
| Four, with score defined below | (29,33,8,3) / 73 |

## A single preparation realizes all the triples

Use the common random ray v from the [finite third-moment experiment](pair_triple.md#local-terminal-measurements). On each trial choose one of three preparations, with probabilities

    [ 2(1−q)(5−3q), 32q(1−q), 27q² ] / Z.

At q=1/2 these are (14,32,27)/73. All six holders receive the same local preparation, independently sampled conditional on the choice and the ray. The three possible local density matrices are vv†, (I−vv†)/2 and I/3. Leave the settings outside the measured register. The common six-fold product commutes with every exchange, so each individual free visit preserves the mixture. This construction also works for an arbitrary number of holders.

To check any triple, the first three ray moments are the symmetric projectors divided by 3,6,10. Expanding the three product preparations gives their probabilities **per label** in the three sectors,

    (1/10, 0, 0),       (1/20, 1/32, 0),      (1/27, 1/27, 1/27).

The stated mixture gives (1,q,q²)/Z. Tracing out one holder gives the pair. The full six-holder reference is faithful because the last preparation has positive weight. At q=1/2 its smallest eigenvalue is at least 27/(73·729). Both signs of each [marker change](six_radii.md) through amplitude 1/512 fit. The computed slopes recover the four interior means on all four changes. At each end use twice the pair slope divided by s.

**Three-colour check.** On 288–291–290 take the direction 123 minus 111. Its score change is 3/2. The prediction β·3/2 = ln 2 agrees with the derivative from the complete triple list. The matrix identity for the logarithm verifies the equality for every trace-free direction, including the alternating sector. A central difference at ±2⁻¹⁸ checks this particular example on fresh preparations.

**A reference control with identical pair readings.** In the [earlier symmetric mixture](joint_clock.md) set a=22/73. Every pair then has the very same density matrix, so even a complete pair measurement cannot distinguish the two references. The alternating outcome has probability 17/657 instead of 1/73. Error below .006 on each calibrated rate separates them. The three-colour entropy slope differs by more than .02 nats. Saturation on the triple is a separate test. It cannot be inferred from pair agreement alone.

## Why a fourth holder matters

On four holders try the same prescription with C₄ the sum over all six pairs and any independent positive coefficient. Demand complete Gibbs marginals, or the corresponding sector weights on the four and all of its triples. In the latter case use the mean over the four triples. A four-holder Gibbs list has per-label weights proportional to 1,u²,u³,u⁴ for 0 < u < 1. The multiplicities and restrictions are

| C₄ | Rank | Triple symmetric | Mixed | Alternating |
|---:|---:|---:|---:|---:|
| 0 | 15 | 15 | 0 | 0 |
| 2 | 45 | 15 | 30 | 0 |
| 3 | 12 | 0 | 12 | 0 |
| 4 | 9 | 0 | 6 | 3 |

These are traces of the sector projectors against the lifted triple projectors. The [test](test_joint_regions.py) constructs the projectors as polynomials of the swaps and checks each partial trace. For arbitrary coherences, averaging each lifted triple projector over its four placements gives an operator scalar within each C₄ sector. This follows directly by summing the four permutation expressions, also checked as a matrix identity. Dividing the resulting three totals by 10,16,1 gives unnormalized per-label weights

    w₀ = 3(1+u²)/2,     w₁ = (30u²+12u³+6u⁴)/16,     w₂ = 3u⁴.
    w₁² − w₀ w₂ = (9/64) u⁴ (u−1)³ (u+7) < 0.

A common triple Gibbs list would give zero. Thus the one-sum maximum entropy prescription cannot hold simultaneously on these two sizes, even with separate positive scales. More generally, if the four triples each obey the triple prescription at the *same* pair mean, their q values coincide, so the averaged test applies. The conclusion uses the sum over **all** pairs. A distance-weighted stress, a boundary term or a different reader changes the test. The [four-holder readout](joint_four.md) recovers the missing information with an additional pair comparison and a four-holder coherence measurement.

## 2b · What the result supplies

A common pair calibration now predicts a nontrivial triple modular response on full colour support. This is a finite matter comparison toward [the regional Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). It uses no change to the repair law. These probability tables do not establish a proper ball, area, saturation at fixed proper volume, the action unit or a gravitational coupling. Entropy maximization at **fixed score** and entropy stationarity at **fixed proper volume** are distinct requirements.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.joint_regions"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_joint_regions"
~~~
