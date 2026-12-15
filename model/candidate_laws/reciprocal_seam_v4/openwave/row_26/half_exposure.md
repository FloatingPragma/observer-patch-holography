# How much of the action can one half read?

**Three holders can recover their full share of the exchange score from local repeats during five visits.** They need the middle contact with the other half. Even complete measurements of their undisturbed triple on separate copies at any number of ages can miss a change that one holder reads across that contact.

[Exact readings](half_exposure.json) · [Calculation](half_exposure.py) · [Tests](test_half_exposure.py) · [Independent face prediction](face_score.md)

## 2a · The instrument

Use the [Level 4 guide](six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Label 288, 291, 290, 481, 483, 480 by 0…5. Keep the same exterior, parked lowers and equal charges, with a supplied colour singlet. B serves 01,23,45 and A serves 12,34. Start just before B. Number the next five visits B,A,B,A,B by 0…4 on the enrolled records including waits.

On a fresh matched copy one holder reports its colour immediately before and after one chosen contact. Keep every trial. There are no earlier probes. At 01 use 288, at 12 use 291 and at 23 use 290. The left half can compare these records without a report from 481. This is a simulated follow-up. A repeat measures a history and disturbs the measured copy.

Write p for the odd exchange probability immediately before contact, e for equality of the two input names in a common basis, and r for one holder repeating. In a singlet the pair is invariant under common colour rotation. Thus p=1−2e. After the first local projection an equal name repeats with certainty and an unequal one repeats with probability 1/2, even with spectators. Hence

    r=(1+e)/2=(3−p)/4.

A separate two-holder equality setting checks the calibration. For a turn exp(−2iθP), P the odd projector, 1−r=(1−e)sin²θ. The ratio at the native turn is 1/2, compared with 1/4 at θ=π/6. The repeat alone cannot distinguish π/4 from 3π/4. We use the registered turn and its branch. Outside the singlet the [four comparison settings](one_visit.md) give the same relation on averaging.

## 1 · Independent action derivative

Let pᵢⱼ(k) refer to visit k. Form the following sums of live prices.

    L− = 2p₀₁(0)+p₁₂(1)       L+ = p₁₂(3)+2p₀₁(4)
    a  = p₀₁(2)              c  = p₂₃(2)

The [ordered scores](stress_balance.md) on 012 immediately before and after the middle B are

    before   (2a, L−, L+−a+c)
    after    (2a, L+, L−−a+c).

Indeed the end score is twice its adjacent price. Each active price is preserved through its own turn. Across inactive 01 during the two A visits the [local recursion](past_price.md) transports the end score to or from site 1 with the active price difference. Across inactive 12 at the middle B it exchanges the two interior scores with the same correction. The sum on 012 is unchanged through this B. It need not be conserved through A.

Write E for the average of the two rows. For any real w on 012,

    w·E = (w₁+w₂)(L−+L+)/2 + (2w₀−w₂)a + w₂c.

This is a derivative of the actual product of turns. For each active contact with coefficient h on the right, use the virtual exposure 1+sh in exp[−i(π/2)(1+sh)P]. Remove the common electric phase. For the full five-visit product U(s), the product rule at s=0 gives

    i U† ∂ₛU = (π/2) w·E

as an operator, since each term is its odd projector pulled back by the unprobed earlier turns. The score on the right is also pulled back to launch. Only the nominal turns are needed for the readings. Tests compare the derivative with the ordered scores directly on all five singlet columns.

For w=(1,1,1) the six coefficients are 2,1,1,1,1,2 in the order 01,12,01,23,12,01. This measures the left total. Add its reflection to obtain the conserved Q on the entire guide. Absolute errors ε per repeat cost at most 32ε on the left total and 64ε on Q. In the class of separate live-price means these five consecutive visits are sharp for Q. The thirteen active pulls and the identity have real Hermitian rank 14 already on the singlet. Consequently the coefficients are unique, even allowing an added constant. Omitting any required term leaves a component outside the measured span. Small opposite multiples of that traceless Hermitian component about the uniform singlet yield identical retained rates and different answers. This excludes nonlinear recovery too. Both four-visit starts are contained here because the first unprobed B is invertible and Q is conserved. No lower bound on other instruments follows.

## A boundary test on both visits of every sweep

Use the [balanced preparation](three_balance.md) ρ★=(I+12Z)/17 on the five singlets. Before A supply ρ★+tX, and let A act for the B launch. In the [sweep coordinates](held_pressure.md) use the unique direction with slopes (trace,o,m,i,d₀₁₂)=(0,0,0,1,0). The receipt gives X in the basis I, real and imaginary Hermitian parts of F and F² for F=BA. Prepare the corresponding probabilities in the sweep eigenbasis, with no label read. The change commutes with F, and |t|≤1/42 suffices for positivity by tr X²=6806/1225 and minimum reference eigenvalue 1/17.

The tests trace out either half of X and AXA† in the full 90 colour words. All four reduced changes vanish exactly. Therefore even arbitrary tomography on a single half at each stop on unprobed copies misses this change. It leaves every entropy of either such marginal fixed. There is no restriction on joint readings involving the opposite half or earlier probes on the same copy.

At both stops the ordered scores of 290 and 481 each rise by t. The other four hold. The left total is 78/17+t, Q=156/17+2t. Across 23 observer 290 repeats with probability 9/17−t/4. The two extreme preparations differ by 1/84, distinguishable at absolute error below 1/168 per arm. A single boundary history thus distinguishes a source change missed by terminal half records. The two arms require sweep steadiness only. The stronger assumption of separate A and B invariance would exclude this tangent.

## 2b · What the exposure does and does not calibrate

For nonnegative w all coefficients can be nonnegative exactly when w₂≤2w₀ in this window. For the uniform left half they can even be generated by taking the mean of two endpoint variations. Keep the right side zero. At the two outer B visits take (13/6,11/6,0) on 012, at A take (0,1/3,5/3), and at the middle B take (1,1,2). Every left holder then accumulates 16/3, including waits. A static contact profile, even multiplied by a common visit gain, cannot give this response. The 23 to 01 ratio changes from zero to one and back.

These are virtual changes of exposure in the specified turn interpolation. An imposed timing pattern gives no independent identification of a proper lapse. The current test fixes a dimensionless action response including its boundary term. Identifying this with the stress of a physical region, calibrating elapsed time and verifying an independent fixed-volume area response remain separate tasks.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.half_exposure"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_half_exposure"
~~~
