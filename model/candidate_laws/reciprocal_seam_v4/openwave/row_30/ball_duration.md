# Does agreement on total duration fix a regional comparison?

**For the conserved projection the total, its first spatial moment and the filter success rate all agree. A quadratic weighting of the nine links separates the same two launches by π/640 radians per count per attempt.** The finite delays approximate the projected comparison within the error below. The middle link alone sees the largest difference. These are predictions for a finite guide. The weighting is a calibrated detector choice, with no measured proper radius.

[Delayed link readings](ball_duration.json) · [Calculation](ball_duration.py) · [Exact integer test](test_ball_duration.py) · [Total duration](end_duration.md) · [Regional stress requirement](../consensus/reciprocal_radar.md#a-sharp-conditional-test-of-the-regional-material-normalization)

## What each link measures

Use the neutral [Level 4 guide](README.md#the-comparison) in physical path order, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All ten holders count continuing records from release including waits. The archive supplies the wiring. These are simulated follow-ups. One upper moves among nine vacancies at zero field. Number the holders 1 through 10 and links 1 through 9 from the left.

    1207 → 1204 → 1192 → 1236 → 1239 → 1238 → 1244 → 1247 → 1245 → 1237

Prepare the normalized sum or difference of the two endpoint placements. Compare a sweep U to an equal-duration hold and keep output F = (I+iU)/2. This requires the [calibrated coherent port](end_duration.md#a-sign-calibration-with-one-neutral-upper). The first visit A acts on odd links, the second B on even links. After the port, wait the sum of ten independent uniform draws from 0 through 127 sweeps. Read an odd exchange sign just before its own visit. Use fresh trials per link. Count a filter failure as a miss. Summing frequencies and multiplying by g = π/4 gives the duration comparison per count, since one odd answer costs 2g at that visit and each sweep spans two counts.

For the weighted comparison accept an odd answer on link j with probability

    wⱼ = 1 − (j−5)²/16.

Draw a number uniformly from 0 through 15 and accept below 16−(j−5)². Check the electronics on even and odd combinations of the two adjacent placements at the detector input. The even rate is zero and the odd rate is wⱼ. The profile uses link indices and has the shape of the radial part of a ball kernel. Its width and normalization are supplied.

| Per original attempt | Sum | Difference |
|---|---:|---:|
| Port success | .75 | .75 |
| Odd frequency on 1236–1239 | .075 | .025 |
| Odd frequency on 1239–1238 | 0 | .100 |
| Odd frequency on 1238–1244 | .075 | .025 |
| All links, radians per count | .39269908 | .39269908 |
| Linear weights (j−1)/8 | .19634954 | .19634954 |
| Quadratic weights wⱼ | .20371265 | .20862139 |

Reflection preserves the launch sum and commutes with each visit, so the middle odd frequency there is exactly zero at any delay. Marking the launch end destroys the contrast and gives .20616702 for either quadratic reading. All comparisons include the port success rate. Applying the same weights to the conditional outputs alone would change the units.

## Why only three projected link readings differ

The following identity holds on every even open path of n ≥ 4 holders with one neutral upper, zero field and the same two alternating matchings. Write X,Y for the permutation matrices of the first and second matchings, R = YX and U = BA for the actual turns. Write Π for time averaging over sweeps, retaining the diagonal blocks of equal sweep phase. For link j define Oⱼ as the odd projector onto the normalized difference of its two placements. At the start of a sweep the link response Dⱼ is g Oⱼ on odd links and g A†Oⱼ A on even links. Put Pⱼ = Π(Dⱼ), P = Σ Pⱼ. Then

    Pⱼ = P [I − (Rʲ + R⁻ʲ)/2] / n.

**Derivation.** R is the cycle 1,3,…,n−1,n,n−2,…,2. In that cycle the two ends of link j are j steps apart up to orientation. Both reflections X,Y send each Fourier mode k to a multiple of −k. On a paired plane k,−k with 0 < k < π, each matching has one odd direction. The compression of Oⱼ into this plane must lie on its own matching's odd ray. Its trace there is 2(1−cos(jk))/n by the two endpoint amplitudes of the Fourier modes. This gives its coefficient on that ray.

Put T = iU. The real part (T+T†)/2 on this plane is (1−cos k)I/2 by multiplication. Distinct planes therefore share no sweep phase. On a T eigenray with multiplier z = exp(iθ), the equation (I+iX)v = z(I−iY)v gives (⟨X⟩−⟨Y⟩)sin(θ/2) = 0. Here θ is nonzero and ⟨A†YA⟩ = ⟨Y⟩ since B preserves Y. Each matching contributes half the total projected mean, which proves the formula on every such ray. The plane has distinct multipliers since its determinant is one and its real part lies strictly between zero and one. The uniform mode gives zero. On the remaining k = π ray X acts by −1 and Y by +1. Its total is g, with 2g/n on odd links and zero on even links. This completes the proof.

The bracket in the identity commutes with both matchings. By the [total sign identity](end_duration.md#a-sign-calibration-with-one-neutral-upper),

    F†PⱼF = g Q [I − (Rʲ + R⁻ʲ)/2] / (4n),
    Q = 2I − (1−i)U − (1+i)U†.

The launch contrast is twice the real part of the corner entry. The first row of Q starts with 2, (−3−i)/2, (−1+i)/2 and is otherwise zero. For n = 10 only j = 4,5,6 move the right endpoint into this support. The respective contrasts are g/20, −g/10, g/20. Thus a general assigned weight gives

    Δ = g (w₄ − 2w₅ + w₆)/20.

For the quadratic detector Δ = −g/160. The [integer check](test_ball_duration.py) verifies all nine operators independently. Clearing powers of two, each proposed projection commutes with U and its residual is orthogonal to the first ten powers of U. These span the commutant by [the certified distinct phases](test_end_duration.py).

**Resolution.** Each active sign is a rank-one projector. The same spectral check bounds each unwanted cross term multiplier by .0415 per independent delay draw. By Frobenius duality each sign rate differs from the infinite average by at most .0415¹⁰ before rounding. The two-arm weighted error is below 18g × .0415¹⁰. An absolute error of .0001 in every joint accepted frequency costs at most 18g × .0001 < .00142, enough to resolve the contrast. This is a sensitivity requirement on the whole measurement.

## What follows for a regional source?

The two signs give identical reduced inputs on every interval omitting either endpoint, and identical total filtered response. Weighting any sum of strictly shorter, instantaneous launch terms separately would still give equal answers. The later contact measurements distinguish them. This rules out using the local decomposition of the total sign formula to infer these particular regional duration readings. The information reaches the detector through free motion and the supplied comparison.

The [regional Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L278) require an independently normalized material stress on matched proper regions and its conservation. Here the weights act on resolved duration reports after a delay. A [separate entropy test](pair_entropy.md) compares full and binary reports. There is no independent stress, area, proper clock or tensor reconstruction on this guide. A spatially varied physical lapse has not been applied.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -W error -m "$p.ball_duration" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_ball_duration" "$p.test_end_duration" "$p.test_duration_filter"
~~~

Omit `--mounted` to use the deposit alone.
