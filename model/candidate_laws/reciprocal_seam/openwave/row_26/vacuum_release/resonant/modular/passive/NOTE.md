# A receiver can weigh an exchange without sending in light

After one exchange the outside observers can recover **0.00835461 units of extra work** even in the case where a weak probe gives the same average magnetic reading as the reference. They measure the chance that their own colour returns. The calculation resolves the difference in simulated means. The largest change of probability in this case is only about **3.5 parts in a trillion**.

[Design](DESIGN.md) · [Simulated comparisons](readings.json) · [Replay](measure.py) · [Record checks](test_exterior.py) · [Lean implications](Exterior.lean)

## Who compares what?

Use the [same ten openings](../README.md), minimum fields and symmetric colours as in the [echo tests](../LIGHT.md). On the fully enrolled Level 4 sphere the stock at 0, 256, 512, 768 and 1024 changes by one balanced dressed exchange at one of their five rim seams. Pick the seam uniformly with a classical draw on each copy. Withhold the choice from the receiver. Compare against a bank with the same word frequencies and all coherences between words removed. No selection on the final word or field is allowed.

The archive supplies the chart of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The preparation, exchange and detector are commissioned. The c2–c6 declarations of [Reciprocal Seam](../../../../../../SPEC.md) apply. Count two local field comparisons from enrollment on each receiver's record program. The comparison of indices uses c3.

* For face 5 put a lower at 261 and colours at 263, 269 and 306. Its minimum field is a gradient with potential supported at 261. Its energy cross term with any rim minimum is zero by the divergence equation at 261. The receiver does nothing before the reading.
* At the terminal comparison, hold c2 fixed. Split the colour of 263 against vacant 262 by the same balanced exchange as at the source. Tour the vacant face from 262 and apply the inverse split. Ask 263 whether the colour returned. In the parked arm the tour carries nothing. In the other arm the tour leaves exactly one loop per turn. The split and its inverse cancel their writes upon return. The replay checks both orientations, the stocks and signed writes.
* Repeat for four and eight turns on separate copies. Predict twelve. Use separate receivers 519, 775, 1031 and 1035 for faces 155, 291, 427 and 3 on other copies. The stars stay at least five seam hops from the rim. Some placements share a site, so they are never used simultaneously. The receiver on one face suffices only if the five contact means agree by symmetry.

## Decode the returns

The colour-return effect on the field is $(1+\operatorname{Re}D(nv))/2$. Here $D$ is a Weyl displacement and $v$ is the unit face loop transported back through the two free steps. Let $d$ be the unit transverse source write, $a=\operatorname{Im}(d^\dagger v)$, $b=\operatorname{Re}(d^\dagger v)$ and $V=\|v\|^2$. The unit magnetic pilot at comparison two is $g=\mp 1/27$, with $a=-g/(2\kappa)$ and $\kappa=18$. All off-axis pilots vanish. At comparison one even the axial pilot vanishes. The c5 calibration supplies $|b|=0.00229365936$ and $V=0.07300993336$. The two signs reverse together. No work or gravitational calibration enters these numbers.

For a swap of magnitude $q$, the two parked–exchanged matrix elements involve

$$
 \langle0|D(\pm nv)D(qd)|0\rangle=
 e^{\pm i nqa} e^{-n^2V/2} F_q e^{\mp nqb},
 \qquad F_q=e^{-q^2\|d\|^2/2}.
$$

The imaginary part of their average enters with a minus sign from the balanced exchange. The reverse transition gives the same real coefficient. Terms with two parked or two exchanged arms cancel against the dephased bank. Thus the difference of return probabilities at the port facing contact $e$ is

$$
 r_n = \frac{e^{-n^2V/2}}{10}
       \sum_{q=1,4}x_{eq}\sin(nqa)\sinh(nqb),
 \qquad x_{eq}=2F_q\operatorname{Re}\rho_{ij}.
$$

The factor $1/10$ includes the seam draw and the return port. Even if $b$ is nonzero elsewhere, a zero retarded pilot makes that contact invisible. In particular the first comparison gives zero. This is a delayed source signal. The pilot's arrival count has not changed.

The replay constructs the return operator directly from the four coherent paths for each input word, grouped only by equal final material word. It checks the formula on the entire off-diagonal matrix. The ratio of the two coefficients at four, eight and twelve turns is 16.00269, 16.01076 and 16.02421. The first two settings therefore separate the two signed transfers. The weak mean alone only gives their combination with ratio 16. Summing $-(x_{e1}+x_{e4})/2$ over the five ports gives the change from 52. [Lean](Exterior.lean) verifies the inversion and the two contrast tests. The field law, calibration, arm algebra and numerical gains enter separately.

| Preparation | Local work change | Inferred from the first two returns |
|---|---:|---:|
| Uniform even | −0.97983641 | −0.97983200 |
| Alternating sign | +0.97983641 | +0.97983200 |
| Fixed work | 0 | −0.00000734 |
| Same weak light | +0.00835461 | +0.00835762 |
| Incoherent, one word, imaginary coherence | 0 | 0 |

Ten localized real pairs test the two transfer directions at all five positions. The comparison predicts the twelve-turn difference within $1.6\times10^{-14}$ on all seventeen banks. The maximum inverse row sum is below $2.301\times10^9$. Rounding each probability to $10^{-14}$ gives a work error below $5(2.301\times10^9)10^{-14}<0.000116$ by the row bound. Using the **sum** of the two signed inverse rows gives an absolute row sum below $2.157\times10^9$, hence work error below $0.000054$ including the factor one half. The held reading has gain below 0.464. These bounds condition on the calibration and arithmetic. They omit sampling and systematic error. For scale, independent Bernoulli banks and a union bound over 30 means would suffice at $4.36\times10^{28}$ trials per bank for $10^{-14}$ sampling error at 99% simultaneous coverage. No such sampling is claimed. [Two encounters](../../../../../row_27/phase_source/stationary/revisit/NOTE.md) give a much larger signal in a different instrument.

## Does this give the boundary cost in the Einstein proof?

The [stationary work contrast](../virial/total/NOTE.md) changes the work while cancelling the first-order Gaussian dressing response. The equal-work control changes the dressing. A calibrated boundary reader linear in the two transfers would need zero response to the latter and a loss of $\log(3/2)$ times the work gain in the former, in entropy units. These two tests suffice in the [symmetric additive class](../partition/NOTE.md).

Every measured port return increases for **both** comparisons and its reference probability exceeds one half. Hence the raw binary entropy falls on both. Even an arbitrary nonzero positive weighting of these entropy changes fails the fixed-work control. Using the inversion to compute the desired loss from the measured work would only repeat the work measurement.

One can also ask whether the entropy of *all* outgoing transverse radiation pays this cost. For one balanced exchange the answer is exact. For a given seam the swapped words are distinct, as are the parked words. At fixed word probabilities the only changing terms after forgetting matter are parked–swapped interference terms. For a real preparation change these have imaginary coefficients, from the factor $i$ on the swapped arm. The reference has real coefficients. The common span consists of the vacuum and the displacements $\pm d_e,\pm4d_e$ at each of five seams. Their Gram matrix is real, including after common free propagation. Its real square root gives an orthonormal representation on the support. The reference has full rank there because every arm has positive weight.

Opposite changes therefore give conjugate radiation matrices in that frame. Their spectra coincide. The entropy derivative vanishes, and the modular response relative to the radiation reference is exactly zero since its log is real symmetric. A receiver can still distinguish the two through the signed interference in its own record. This calculation concerns one classical setting draw, unchanged word probabilities and unconditioned transverse radiation. The conditional entropy of [one neighbour's answer](../partition/bit/NOTE.md) behaves differently. Neither calculation by itself calibrates a proper area at fixed volume.

The [spectrum replay](spectrum.py) retains overlaps between all five seams. The [21 reference eigenvalues](spectrum.json) give entropy 0.10459194 nats. At offsets of ±0.08 along each of four real preparation changes, opposite signs agree in entropy to within $10^{-13}$ in the calculation. The even preparation lowers it by about $5.92\times10^{-7}$ nats for **either** sign. The [independent checks](test_spectrum.py) cover all 45 real off-diagonal directions. Ten change the outgoing radiation matrix, all in its imaginary part. The zero slope therefore coexists with a resolved signal and a finite entropy change.

From RER with the adjacent Collider checkout run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.passive
python -B -m "$m.measure" --verify
python -B -m "$m.spectrum" --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/passive
~~~
