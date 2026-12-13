# Could two independent signals give the compact readings?

**Two independent signals can reproduce even the complex return of the compact pair within three billionths. They cannot also reproduce its conserved sign sum or its duration response.** At a matched return the compact signal gives a **smaller** sign sum and a **larger** duration response. The sign comparison detects interaction at zero applied kick, where the [momentum-only lower bound](../../research/tie_price/BOUND.md) vanishes. The duration comparison excludes reading the sign difference as a positive energy deficit on this calibration.

[Predicted records](pair_reference.json) · [Calculation](pair_reference.py) · [Checks](test_pair_reference.py) · [Direct duration experiment](pair_work.md)

## Measurements and independent comparison

Use the same [200 holders from 4174 to 175](walls.md) on Level 4, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. The simulated two-upper launches use zero field, fixed exterior, the same inverse prefix and kicks 0, ±.06. One sweep is five matched continuing counts, including waits. Measurements are terminal on separate copies. No centre tracking or identification of individual markers is needed.

* Measure the complex return t against a bypass, with plus probabilities (1+Re t)/2 and (1+Im t)/2. Calibrate the common phase with the uniform amplitude over all placements of the same number of uppers. Each swap fixes that reference.
* Read the [end-corrected sign sum](../calibration/INVARIANT.md) Q after the prefix and even layer. The weighted random odd probability is Q/598. Both t and Q survive any additional complete sweeps before the tests.
* Separately compare the [conserved duration mean](pair_work.md#why-finite-windows-suffice-on-the-actual-calendar) against the corresponding uniform reference. The exchange coefficient g=π/4 comes from the common source calibration.

The independent model evolves one upper on each of two copies of the same open guide. Use the product sweep and product uniform reference, and add the two sign sums and the two duration means. Allow **any joint input**, including entanglement and correlated mixtures. This comparison permits overlapping wave profiles on different copies. Later we test actual spatial separation on the original guide too.

| Launch | Re t | Im t | Q | Independent Q at this t, lower bound | Duration, radians per sweep |
|---|---:|---:|---:|---:|---:|
| Compact, unpushed | −.278580 | −.960411 | 3.199402 | 3.9977 | 2.509 to 2.513 |
| Compact, either kick | −.278392 | −.960211 | 3.199706 | 3.9970 | 2.393 to 2.628 |
| Independent, matched return controls | same within .000000003 | same within .000000003 | 4.771 to 4.778 | | 2.074 to 2.080 |

The controls fit only t using three pairs of stationary single preparations. The receipt lists the weights and ranks ordered by increasing single frequency from rank zero. Their duration readings use the actual odd probabilities in the two layers. The inequalities below do not use fitted weights.

## What one single fixes

Work in the aligned two-layer sweep V=BA, even then odd. On an eigenvector with multiplier exp(−ix) let a and b be the probabilities of odd exchange in A and B respectively. A single upper gives at most one odd answer per layer. Since Av=exp(−ix)B†v, b is the same before and after A and

    1−a−ia = exp(−ix)(1−b+ib).

The arguments give 0≤x≤π. Equal moduli require a=b or a+b=1. In the first case tan(x/2)=a/(1−a), allowing the endpoint by continuity. In the second case x=π/2. Therefore the duration mean divided by g and the [independent sign identity](../calibration/RESPONSE.md#a-reduction-forced-on-the-neutral-path) give

    p(x)=2(a+b)=2−2 cos x/(1+sin x),     q(x)=2(1−cos x+sin x).

Every ray within a degenerate phase block gives the same answer, so the conserved means are scalar there. The prefix derivative telescopes as in [the window proof](pair_work.md). Even if two product phases coincide, a sum of single-guide observables has no cross term between different pairs of phases since at least one unchanged factor must have nonzero overlap. Thus one can average the next inequalities over the joint phase distribution on any input.

## The sign bound and what it implies on one guide

For x,y in [0,π], put u=(x+y)/2, c=cos u, s=sin u and d=cos((x−y)/2). Then |c|≤d≤1. The independent lower bound is

    q(x)+q(y) ≥ 2[1−cos(x+y)] + (3/2) sin(x+y).

The difference is 4[c²+(s−c)d]−3sc. For c≤0 this is nonnegative. For s≥c>0 take d≥c. For s<c take d≤1 and use c−c²=cs²/(1+c)≤s²/2. The difference is at least s(4−2s−3c)≥0. Consequently every independent input satisfies

    W = 2(1−Re t) − (3/2) Im t − ⟨Q⟩ ≤ 0.

**Finite distance consequence.** On the actual path embed each two-address word x<y as the ordered tensor |x⟩⊗|y⟩. For gap at least four the two independent turns cannot meet within a sweep. The sign terms, each acting on at most three addresses, also reduce to single contributions. In fact the discrepancy operator between the actual W and the compression of independent W has rows and columns only at gaps ≤3. The [matrix check](pair_reference.py) verifies this directly on all 19,900 words. It uses the difference of Q at the aligned start and both sweep quadratures. All entries times 16 are Gaussian integers, obtained by short sums and products of exact binary fractions. Rounding their moduli **up** to integers gives maximum row sum 126 in those units. Hermiticity bounds the operator norm by 126/16. Therefore

    W ≤ (126/16) Pr(aligned separation ≤3).

Both compact launches with kicks and the unpushed one give W>.79, forcing probability above .10 at **every** aligned sweep stop. This weaker guarantee than [the reflected-wave result](walls.md) requires only the readings and the specified dynamics. It applies even to an unknown preparation. It does not exclude intermittent splitting and later reassembly.

## The opposite ordering on duration

Let T=4 atan(1/2), λ=exp(−iT)=(−7−24i)/25. Read the minus probability with the moving arm multiplied by conjugate(λ). Four times this probability is the mean squared chord from λ, δ²=2(1−Re(conjugate(λ)t)). The compact readings give δ<.03. Every independent alternative passing this same test satisfies

    duration ≤ g [8/3+(40/9)δ] < 2.200 radians per sweep.

Indeed at fixed h=x+y≤π the maximum of p(x)+p(y) is 2p(h/2). The derivative p′(x)=2/(1+sin x) is at least p′(h−x) on 0≤x≤h/2. At h=T the maximum is 8/3. The derivative of the maximum is ≤2, so the excess above 8/3 for h≤π is at most π times the chord. For π≤h≤2π the chord is at least 6/5 and the sum at most 8. The coefficient 40/9 covers both intervals. Average and use Cauchy to replace mean chord by RMS chord.

## Limits of the inference

A .0001 vector error on the specified spatial launch changes W by at most 2(.0001)(28+2.5), since ‖Q‖<28. An extra .000001 absolute error per probability costs at most .000605. The [tests](test_pair_reference.py) verify both margins and δ<.03. These are calibration requirements. The control matches use nominal simulated rates.

The earlier [two high singles](pair_work.md) cost more than the compact target, but fail the return test. Independent signals that pass it cost less. This comparison resolves an ambiguity between measured charges and a duration response on the neutral guide. It does not supply a conserved transferable breakup energy, an absolute rest mass, or the three charged constituents and composite identities of row 13.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$p.pair_reference"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_reference"
~~~
