# What can one outside observer learn about both sources?

**P can recover all stationary singlet statistics at the specified cut.** This takes distributions from 21 stopping marks on fresh copies and a fixed charged apparatus. One sign at one stop already measures [B's switch change](../row_27/one_sign.md) on the steady cosine family. Even perfect knowledge of the source leaves the [physical area test](remote_volume.md) separate.

[Calculation](joined_probes.py) · [Calibration table](joined_probes.json) · [Independent path sum](probe_paths.md) · [Tests](test_joined_probes.py) · [Field handoff](../row_27/joined_light.md)

## 2a · The measurements

Use the [nine named observers](nested_screen.md) on `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive fixes the registration. These are simulated follow-ups with supplied preparations, matched starts, repeated contacts and detectors.

1. Start at the same cut before DG on copies of the stationary colour preparation. Set CDE aside without using their outcomes. Keep the six colours together. In the control prepare HGI and FBA independently with the same respective marginals. At the reference both triples are uniform.
2. On a new release install a lower at D and C, omit E and hold the exterior fixed. Each group is neutral. In contact order CB, CD, GI, DG, GH, BF, BA the outward electric readings in thirds are −3, 0, −1, −3, −1, −1, −1. Each participant counts its own continuing records including waits. Align by the contacts (CB, GI), (CD, BF), (DG, BA), GH and repeat. Use one terminal measurement per copy. An idle CD control preserves the waits.
3. Stop, hold the charges and use the [electric changes](../row_27/joined_light.md) with zero magnetic difference. On P's **first field write** its port 0 reports \(Y=-4T/9\), where \(T=1_{H\ {\rm lower}}-1_{I\ {\rm lower}}\). P is 1549354416. The field start is separately marked. The handoff is supplied. There is no clock spanning the trials, and the two programs do not run simultaneously.

C's probability of retaining a lower at 5 is .39080405 in both controls. At 6 it is .43161343 jointly and .47740577 independently. Even with **both whole triples unchanged**, the first [invisible drive](singlet_modes.md) changes the mean CD reading at 6 by .00641650 and the mean T at 8 by .00049238 per dial unit. Holding CD idle removes both changes. This distinguishes a joint preparation from a product. The difference alone establishes neither entanglement nor signal speed.

## The 21 stops

For each of the material counts \(8,9,12,13,\ldots,44,45,48\), P records the frequencies of its three outcomes. Retain every trial. Form the mean of T and of \(T^2\), in that order. Reserve the square at 9. These are 41 independent real readings. They describe an ensemble. One history does not identify its own preparation.

Let F be the five-write sweep of the **original** nine holders. Subtract the [full-rank reference](nested_screen.md). In the singlet representation use the trace-zero directions
\[
 Y_f=(f(F)-I\,{\rm tr}(f(F))/42)/42,
\]
where f is the cosine or sine of k times the eigenphase, alternating for k from 1 through 20, then sine at 21. The sum of the absolute dial values can safely reach 1/16. Each unscaled centred function has norm at most two and the unscaled reference is bounded below by 1/6.

Multiply the integer table by \(10^{-12}\). Subtract column zero from the measured means to obtain b. The remaining columns form A. Solve \(Au=b\) for the dial values. A linear functional on those dials now predicts any calibrated reading, including the reserved square. The [test](test_joined_probes.py) uses all 41 dials with alternating signs and linearly increasing magnitudes summing in absolute value to 1/16. It predicts **.3810981061** for the reserved reading, within \(2\times10^{-10}\) of its replay. This is a numerical consistency test on the same dynamics.

**Why this covers every stationary singlet input.** The 41 output columns are independent by the certificate below. Hence the 41 traceless functions of F are independent before discarding any holder. With d distinct eigenphases at most \(d-1\) such functions exist. Thus F has all 42 phases distinct. Every stationary mixture is diagonal in that basis, and its difference from the reference lies in this real span. Positivity restricts the allowed coefficients. The 1/16 bound guarantees a neighbourhood, without restricting the linear identity to that neighbourhood.

With a fixed detector, each stop supplies at most two independent numbers. The entire passive exterior record factors through the same ternary outcome on this handoff. Twenty stops cannot distinguish an open 41-dimensional family. This minimum concerns the pool of distinct available stops on that apparatus, even if a choice among them depends on earlier independent trials. A joint reading on [varying sets of six](singlet_modes.md) asks a different question.

## Numerical certificate and resolution

The [calculation](joined_probes.py) separates the input by total colour counts. Permuting colour names preserves the singlet density and every terminal charge probability. Only partitions 222, 321 and 330 occur on the singlet, with multiplicities 1, 6 and 3. The independent controls include four more partitions. The six-site blocks are formed with integer arithmetic by summing over the same discarded CDE word on both sides. The [test](test_joined_probes.py) checks the seven local turns against interval coefficients, the schedule against dense evolution on the one-colour sector and the early readings against [independent interval sums](probe_paths.md).

* A rounded inverse X has Frobenius norm below \(5.5\times10^6\) and \(\|XA-I\|_F<10^{-4}\), checked with integers. Even a change of \(2\times10^{-9}\) in **each** slope entry keeps the residual below .452. This proves full rank throughout the error box.
* Here is a conservative error budget for ordinary binary64 products and sums, without reduced precision or fast matrix multiplication. For each centred direction the sum of the block trace norms including multiplicities is at most one. Before the partial trace it is the mean absolute deviation of numbers in [−1,1], bounded by their standard deviation. Discarding holders and separating orthogonal blocks cannot increase it.
* There are at most 132 factors through 48, including one idle phase per layer. Every coefficient differs from its interval value by less than \(10^{-14}\). Each row and column has at most two terms. Allow \(2.5\times10^{-14}\) relative to the input Frobenius norm per factor including complex multiply and add. The initial matrix U has d orthonormal columns, \(d\le90\). Unitarity and \( \sqrt{90}[(1+2.5\times10^{-14})^{132}-1]<4\times10^{-11}\) bound the propagated error. Each absolute moment error from evolution is below \(10^{-10}\).
* Group rows of U by the 28 lower pairs. For block input Q each dot-product expansion of a moment has absolute sum bounded by \(\sum_i\|U_i\|_F^2\|Q\|_F\), by Cauchy–Schwarz. Summing over sectors including multiplicities gives less than 91. For the two successive complex products of lengths at most 90 and 8100, allow 16 roundings per term and 256 further roundings for conversion, weighting and summation. With \(\gamma_n=n2^{-53}/(1-n2^{-53})\), \(91\gamma_{16(90+8100)+256}<1.34\times10^{-9}\). Including output rounding and the replay tolerance keeps the total below \(2\times10^{-9}\).

The inverse amplifies experimental errors. For the nominal matrix, a uniform input error ε per centred reading costs at most \(5.5\times10^6\sqrt{41}\,\varepsilon\) in the Euclidean dial norm. The reserved prediction has direct gain below 10.1. Include calibration errors as well, adding at most \(2\times10^{-9}\|u\|_1\) per slope prediction plus the blank uncertainty. No finite trial count or archived precision is claimed.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.joined_probes"
.venv/bin/python -B -m "$p.remote_volume"
~~~
