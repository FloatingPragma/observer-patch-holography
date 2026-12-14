# A stationary sign on faces 40 and 41

**The two stationary preparations have equal local entropy and equal field covariance. Their flux signs differ.** Even discarding the stock result, the lower-price branch gives a positive residual flux with probability .500003197070, the upper with .499996802930. Either branch raises local entropy above the vacuum by more than .00145 nats. The difference of prices cannot be recovered from that entropy.

[Experimental contact](fixed.py) · [Input](fixed.json) · [Pair reader](pair_region.md) · [Calculation](fixed_region.py) · [Results](fixed_region.json) · [Checks](test_fixed_region.py)

## What the receivers need

Use the same prepared Level 3 sphere, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Keep the experimental fixed contact 84–87 active. On fresh copies at any common completed count ask the adjacent field readers for the sign of W = P−rZ from the pair reader. The centred flux subtracts one sixth of the normalized electric circulation from raw flux. A gradient has zero circulation, so this reading needs no stock report. Q is an alternative on separate copies and requires the calibrated gradient subtraction. Include all outcomes. Repeated measurements on the same copy could disturb the preparation.

The archive fixes the chart and the reference reading of zero. Each branch requires its own supplied material eigenvector, c5 fluctuations, zero mean raw flux and a tailored transverse displacement that cancels the branch's mean write. These preparations already give the signal at release. Stationarity preserves it. A terminal mixture of displaced vacua with the same probabilities mimics the whole local reading, so it cannot certify coherent preparation or dynamical formation.

## The two probability laws

Let d be the probability of the lower at 87. The two values are d₋ = (1−1/√(1+36π²))/2 and d₊ = 1−d₋. In the common material coordinates the incident mean is displaced by −d times the transverse write. In the physical field the word with tip b contributes b such writes. Tracing over the orthogonal words thus leaves the vacuum pair oscillator displaced by

    (b−d) a,    Pr(b=1)=d,    a=(.16084379…, −1/6) in (Q,W).

Indeed the raw flux is unchanged. A full jump adds +3 and −3 thirds to the two circulations. Their contributions cancel in Z and add in W, giving −(1/6)·6/√36 = −1/6 after the action and pair normalizations. Z retains its reference law and is independent of the oscillator after subtracting rZ. The covariance gain is d(1−d) aaᵀ. The mean vanishes. Changing branches sends b to 1−b in distribution and reverses both displacements, a unitary parity transformation. All even moments, entropy and the [vacuum entropy derivative](pair_region.md#why-the-reading-is-an-entropy-derivative) agree, the last at .047948411 nats per unit admixture. The conditional prices of the entire contact instead differ by about 1.570 radians per count.

Write x=1/(6√var₀(W)) and Φ for the standard normal distribution function. Positive flux has probability

    p(d)=(1−d) Φ(dx) + d Φ(−(1−d)x).

At the balanced reference −3/2 both branches have d=1/2. Their entire field marginals coincide. This is a change of reference in the interaction. At the archived reference the measured sign contrast is a prediction. It needs errors below about three parts per million per rate including the threshold calibration.

## Conservative bounds

The active areas are one. Each vacuum momentum variance is ν/2 with ν²=λ(1−λ/36) ≤ 9. The pair difference has unit norm and regression only reduces variance. Thus x ≥ 1/√54 > .136. For d=d₋, the contrast 2p(d)−1 increases with x since the Gaussian density is larger at dx than at (1−d)x. Evaluate a lower bound at x=.136. On this interval the Gaussian exponential exceeds .996. Integrating the density difference gives

    2p(d)−1 ≥ d(1−d)(1−2d) x³ · .996 / (3√(2π)) > .00000437.

The inequality uses the integral of t² from zero to x, bounding the difference of exponentials by their argument difference times .996. Absolute errors of .000002 per sign probability suffice under this coarser bound.

For a binary mixture of weights d,1−d the entropy increment over the weighted component entropies is the mean relative entropy to the mixture. Measuring the sign and applying the binary Pinsker inequality bounds this below by 2d(1−d) times the squared difference of the two sign probabilities. The two conditional components here each have vacuum entropy. Their sign probabilities differ by at least .136·.996/√(2π). This gives **more than .00145 nats** per branch. A numerical upper bound of .04212 follows by taking the Gaussian with the actual covariance, which maximizes entropy because its negative log density is quadratic.

Equally mixing the two branches without reporting the choice increases entropy by at least (.00000437)²/2 > 9.5×10⁻¹² nats while preserving the entire covariance. This additional lower bound is small. No calibrated proper region or gravitational weight follows from these field readings alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.joint_field
.venv/bin/python -B -m "$p.fixed_region"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_fixed_region"
~~~
