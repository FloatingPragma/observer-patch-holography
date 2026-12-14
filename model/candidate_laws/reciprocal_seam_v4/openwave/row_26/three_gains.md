# Three paths test an entropy bound at fixed response volume

**Holding the volume of a three-setting signal comparison fixed leaves a measurable change in two settings.** A conditional entropy bound holds for every stationary input on this guide. Pairing the two outer routes with their own reverses gives the opposite area slope. This timing distinction matters before interpreting the instrument spatially.

[Rates](three_gains.json) · [Calculation](three_gains.py) · [Full guide checks](test_three_gains.py) · [Two rotations](word_angles.md)

## 2a · Separate the surveys from the entropy measurement

Use the simulated [Level 4 follow-up](first_replies.md) on 291–290–481–483–480, same fixed exterior. The receipt pins the chart, archive and preparations. Count continuing records from release including waits, with A first. Each setting uses fresh copies.

* At release send on **one** of L, M, R, respectively 291→481, 483→290, 481→480. Read the intended receiver at two. In the other survey wait one undisturbed visit, send on one of these paths in reverse and read at three. Keep the concurrent contacts live.
* Choose one of the twelve test rays uniformly. Replace the sender with that ray or the mixed blank. Count every match and miss. Measure gain as six times the difference of match probabilities, normalized to one at the [correlated reference](contact_clock.md). Use calibrated readers or the [direct-leg controls](reply_gains.md) under their gain assumptions.
* On separate copies measure H in nats from the 108 joint outcomes of the first A, conditional on each common basis and averaged over four. Keep both leaders' colours, both change bits and the waiting colour.

Each sender can vary the fraction of tagged trials about one half, forgetting the draw. The three independent input fractions give a diagonal response of the three match rates. For fixed small tolerances in those rates the allowed input box has relative volume V equal to the reciprocal product of the **reverse** gains. Use the reciprocal product of the first two **forward** gains as its separate two-setting area comparison A. These are volumes and areas in the supplied signal coordinates. The three paths overlap. They are probed separately, without assigning orthogonal spatial axes.

For any launch stationary over an undisturbed A–B sweep put o and i equal to the outer and inner active odd rates at A. The [stationary theorem](stationary_pair.md) gives the receiving sign after the concurrent turn as (o+i)/2 on L and M, and o on R. Reflection interchanges L and R at the next origin. The first-reply gain for sign p is (1+3p)/2. Thus

    forward = (a,a,b),    reverse = (b,a,a),
    a = (2+3o+3i)/4,      b = (1+3o)/2,
    A = a⁻²,              V = 1/(a²b).

Both surveys can be carried out without seeing the entropy table. Stationarity makes the two gains statistically related at the level of their predictions. The six gains cannot by themselves establish stationarity.

## A finite inequality for every stationary comparison with V = 1

Write d=a−1. The joint reference is a product across the two leaders and the wait. Their change bits each have probability 1/3. The [contact formula](contact_clock.md) therefore gives

    ΔH = ln(2) d/3 − D,    D ≥ [(o−1/3)²+(i−1/3)²]/8.

Here D is mean relative entropy to the reference table. Discard all except the two bits. Their relative entropy to a product is at least the sum for the marginals. Apply Pinsker to each and Jensen across settings, using the mean change probabilities (1+o)/4 and (1+i)/4. This works even for coherent inputs.

At fixed V, b=a⁻². With k=(1+a)/a², the two odd increments are −2kd/3 and (4+2k)d/3. Put K=ln(2)/6, fixed by the first variation of the forward area and the contact log ratio. Then

    ΔH + K ΔA ≤ −7d²/36.

Indeed the reward before D is ln(2)(2d+a⁻²−1)/6. Replacing ln(2) by one increases this nonnegative term. Subtract it from the displayed lower bound on D to obtain d²[7/36+(k−1/2)²/9+1/(6a²)]. Thus the first variation vanishes and the finite inequality is strict when a changes. The result applies to this particular joint entropy and this volume constraint.

## A family with nonzero area change

Choose the all-equal word 11111 with probability u=2(1−a⁻²), the [coherent ψ](stationary_pair.md) with probability t=2u+4(a−1), otherwise the reference. Leave this choice unreported. These are stationary mixtures for 1≤a≤21/20. The odd pairs (0,0), (1/3,2/3) and (1/3,1/3) give the desired a and **exactly V=1**. The same algebra defines positive density matrices for a sufficiently small two-sided neighbourhood of one by the strict reference floor. Only the nonnegative mixtures are needed experimentally.

| a | V | A | Linear entropy term | Actual ΔH |
|---:|---:|---:|---:|---:|
| 1.001 | 1 | .998003 | .00023105 | .00006379 |
| 1.01 | 1 | .980296 | .00231049 | −.01017022 |
| 1.05 | 1 | .907029 | .01155245 | −.19786323 |

Taking a finite entropy difference for its slope would even reverse the sign on two trials. The [test](test_three_gains.py) checks the last setting by propagating the replacements through both native matchings on the 243 words, including electric phases. The random odd-pair control gives a=b=1.1 and V≈.7513, failing the volume match.

**Direction control.** If the same two outer routes L,R must each be given a common scale in both directions, take the geometric mean of the two gains on each. Their reciprocal product is 1/(ab)=a at fixed V. Its slope is +1 against −2 for A. Any differentiable symmetric mean returning x on (x,x) has the same first derivative here. No positive entropy calibration works for this alternative. On the last trial the opposite-direction L hit rates differ by .02382. An error of .0001 per raw probability costs at most .0012 per gain. Even the resulting worst-case relative error of the three-gain volume is below .0041 there, assuming exact reference normalization. Exact volume equality above follows from the preparation and propagation, beyond what finite precision alone certifies.

## 2b · What geometry would have to change?

Suppose A and V are the relative proper boundary area and volume of the same smooth ball, with Euclidean reference radius L on a spatial slice. Use derivatives with respect to d at zero. Then A′=−2 and V′=0. **Any differentiable motion of the boundary in unchanged flat space fails.** More generally, for a smooth spatial metric derivative h and scalar curvature derivative S′ on the ball,

    ∫ [(L²−r²)/2] S′ d³x = −2L [4πL² A′ − (2/L)(4πL³/3) V′].

Indeed S′=∂ᵢ∂ⱼhᵢⱼ−Δ tr h. Integrating twice gives 2∫ tr h minus L times the surface integral of its tangential trace. These are exactly the two metric variations on the right. A normal displacement f adds ∫f to the volume derivative and (2/L)∫f to the area derivative, cancelling for every shape. The measured ratios under this identification would therefore require a kernel-weighted mean S′ of **60/L²**, since the kernel integrates to 4πL⁵/15.

A [checked example](test_three_gains.py) at L=1 takes h=−5r²I and an outward boundary shift of 3/2 per unit d. It gives S′=60 everywhere, A′=−2 and V′=0. This tests the geometry formula alone.

This is a conditional geometric discriminator. Nothing in the colour transmissions identifies a path index with a spatial direction or the input box with a proper region. The opposing reciprocal control makes that choice testable. The [physical premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) still require an independent proper survey, common stress and ordinary normalization. No curvature or force has been observed by this test.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.three_gains"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_three_gains"
~~~
