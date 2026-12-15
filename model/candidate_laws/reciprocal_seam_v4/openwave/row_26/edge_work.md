# Can the contact contributions to a sweep phase explain regional entropy?

**The six contributions add to the frequency heard at a leaf. On one measured change all six decrease, while the entropy at C increases and the one at A stays fixed.** This excludes placing the contributions anywhere along the corresponding contacts under the proposed regional kernel. The split depends on how the interactions are turned on.

[Frequency and slope receipt](edge_work.json) · [Calculation](edge_work.py) · [Symbolic and interval checks](test_edge_work.py) · [Regional records](guide_entropy.md) · [Action](edge_action.md)

## 2a · Two independent readings of a stationary preparation

Use [holders A through G](seven_flow.md) on release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are calculated follow-ups, with equivalent copies of the supplied equal-charge one-mark preparation at five, exterior fixed at G, matched trials and continuing local writes including waits. The [two variations](guide_entropy.md) X/7 and Y/7 change the weights of stationary modes around a mixture of quiet fraction 0 < r < 1 and a uniformly placed mark.

At eight read marker probabilities at B and C and odd frequencies on CD, BF, AB and BC. Each odd frequency is one minus twice the match probability in a shared random colour basis. The [stationary decoder](guide_balance.md#a-short-measurement-for-steady-mixtures) gives the seven modal weights. At five, six, seven or eight, other copies yield the sign words for regional entropy. The calibration below uses none of these sign words. The two measurements can share a stop at eight. Stationarity allows predicting other stops on matched copies.

For each mode k, calculate the pre-contact odd frequency pₑₖ(θ) with **all six angles** set to θ. Integrate

    Wₑₖ = ∫₀^{π/2} pₑₖ(θ) dθ.

The [action derivative](edge_action.md#frequencies-slopes-and-order) is ∂ωₖ/∂θₑ = pₑₖ. Track the increasing list of unwrapped phases from zero including the quiet mode. Thus Σₑ Wₑₖ = ωₖ, including the last value 3.294724 above π. This total has an independent interference check at A. Also Σₖ Wₑₖ = π/2 since the odd projector on one mark has rank one. No individual phase reading measures a split. Only θ = π/2 is the registered interaction. All intermediate values use a supplied interpolation of the generator. A direct angle scan would require independent partial turns and fresh corresponding mode preparations, with a terminal pair comparison immediately before its contact.

Multiply W by the changes in the measured modal weights. The entries are slopes of relative radians per four writes, for each contact separately.

| Contact | X/7 | Y/7 |
|---|---:|---:|
| CD or BC | −.01660975 | .01975053 |
| BF, DE, AB or DG | −.01091349 | .06377834 |
| Sum over all six | −.07687348 | .29461441 |

Every native pre-turn odd frequency alone is blind to both changes. The additional terminal comparisons at eight matter. As a deterministic tolerance, errors below .005 in each **decoded modal weight slope** change any entry in the first two rows by at most .005π/2 < .008. This preserves the certified signs below. Stationarity, preparation and angle calibration errors need separate bounds.

## 2b · Same-stop kernel check

Use the proposed flat chart with unit contacts and 1 < R ≤ 2b as in [the regional comparison](guide_entropy.md#2b--a-conditional-test-of-the-common-stress-premise-g2). Give each contact a fixed midpoint with weight Wₑₖ, and multiply its change by the kernel π(R²−d²)₊/R and a common positive conversion. At C the two inner midpoints are half a unit away. The predicted X/7 slope is strictly negative. The measured slope is 4h₃/7 > 0, about .072975 at half quiet. The same contradiction holds for the proposed regional operator entropy with h₃ replaced by k₃.

Moving each point anywhere on its own segment leaves the inner two within one unit of C. At A the AB point also lies within one unit, yet the measured slope there is zero. Even changing the sign of the common conversion would fail at A. The argument holds at **each** stop and for any common mixture. For a positive conversion the sign at C alone excludes any fixed nonnegative spatial weighting of these six shares, even if some contacts fall outside the ball. This requires one weighting per contact shared by all modes and both arms of the variation. A moving support, a changing kernel, a different physical entropy or an extra source term can change the test. A common rest chart and identification of relative phase with energy are hypotheses.

## Why the split is additional information

As a control, increase the four leaf angles first while CD and BC stay off. The intermediate guide has two disconnected three-holder paths and an isolated C. Each path has cotangents (4±√7)/3 for its two nonzero half-phases, by the two-edge determinant. In order the intermediate phases γ are three zeros, twice .848062 and twice 2.293531. Now open CD and BC together. Their **combined** work per mode is ωₖ−γₖ. Degeneracies at the join need no individual leaf assignment. Simple ordering for positive angles follows below. This gives +.097592 for the combined inner slope on X/7, reversing the common ramp's −.033220. Both give the same final frequencies and native readings. The control shows ambiguity in the assignment. It supplies no successful regional fit.

## Certifying signs without trusting the quadrature

Write t = tan(θ/2), s = t cot(ω/2), B = DᵀD from the action and J = i(L−Lᵀ) for its strict lower triangle L. To include the second stage of the control set z = t cot(θ_inner/2), equal to one on the common ramp. In registered order the pencil is

    2 diag(z,1,1,1,1,z) + tJ − sB.
    Δ = (s−2)(3s−2) − t²,     u = s²+t²,
    Q = (2z−2s)Δ − 2u(2−s),    det = Q² − uΔ².

For t>0 no root has Δ=0, since this would force s=2 and hence Δ=−t². Each inner diagonal cofactor is ΔQ, nonzero at a root. Thus the Hermitian pencil with positive B has simple roots. On the common ramp the pre-turn rates are proportional to the squared components of the null vector, hence to its diagonal cofactors. The leaf to inner ratio is u((2−s)²+t²)/Δ² by the checked minors. One inner share is therefore the integral against **positive** dω of

    Δ² / [2Δ² + 4u((2−s)²+t²)].

The [test](test_edge_work.py) brackets all six roots by determinant signs at every positive endpoint of 2,048 equal intervals in t. The leading minors of 3B+J are positive, as are those of its conjugate. The min-max principle bounds each ordered root's change within a bin by 3/2048. Interval arithmetic bounds the fraction throughout each bin and multiplies by the phase increment from zero or the preceding endpoint. Equal leaf shares follow by subtraction from ω. Projecting on the exact X and Y polynomials gives X/7 slopes below −.008 on every edge and Y/7 slopes above .015. The displayed decimals come separately from integrating the replayed odd rates at 32 Gauss nodes and checking against 64.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.edge_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_edge_work"
~~~
