# Can ordinary charge pulses reveal the cancellation?

**Yes in the finite guide calculation, with very demanding resolution.** Start from the undriven stationary line. A finite weighted sum of the responses to separate pulses detects the rank change on each launch. Stopping the sum after five sweeps misses it on both. This removes the [special oscillating start](hidden_cut.md) from the inference. The short records alone cannot certify the long-time result with this bound.

[Finite sums and short pulse records](cold_cut.json) · [Replay](cold_cut.py) · [Checks](test_cold_cut.py) · [Eight-cut field equation](hidden_cut.md)

## The measurement

Use the same held N or P launch on 1557806147 through 1557806862. The Level 202 radius 7,904 contact map comes from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups with zero exterior, ninth exchange and faces parked, and every electric wait included. Four matched local records make one sweep.

At slot (3,2,1,0,3,2,1,2) respectively on cuts 0 to 7 apply one of the [18 finite phases](nine_scale.md) on a single cut j. On fresh trials the neighbours at cut i report their flux in thirds at their own slot k sweeps later. For k = 0 use only recipients later in the same sweep. The measured derivative matrix is $R_k$. Keep every attempt. On cut 3 the direct 68-count trial gives a slope of −.23831518 on N and −.21061523 on P. The independent spectral calculation predicts both within $10^{-9}$ before rounding the raw means.

At angular frequency w per sweep use the average over T of

    R₀ + Σ_{k=1}^T exp(−ikw) Rₖ.

Take the Hermitian part. The [harmonic response](hidden_cut.md#response-from-the-registered-turns) is Hermitian here. The same impulse data can be used at both frequencies. The calculation evaluates the finite sums by the registered sweep spectrum. Only the 68-count check is a separate new set of direct terminal trials. No long raw campaign is claimed.

| Launch | Centre w | Maximum T | Sufficient absolute error per raw mean | Negative eigenvalues below → above | Five sweeps alone |
|---|---:|---:|---:|---:|---:|
| N | .003419326057 | 16,000 | $10^{-11}$ | 0 → 1 | 0 → 0 |
| P | .001955777724 | 480,000 | $5×10^{-14}$ | 2 → 3 | 0 → 0 |

Evaluate at the centre ±.000001. The smallest absolute eigenvalues at the endpoints exceed .000217 on N and .000005 on P. The sign counts certify a lost direction between these frequencies when the [independently checked sweep gap](sector_clock.md#which-lines-enter) excludes a propagation resonance. They do not establish that the signal is a lightest charged excitation.

## A finite bound from the gap

Let z be a nonstationary relative sweep multiplier or its conjugate times exp(−iw). Centre the observables so that the launch itself drops out. In the ordered response, a partial geometric sum gives $z(1-z^T)/(1-z)$. The harmonic solution uses $z/(1-z)$. Thus the remaining error is controlled by the polynomial $f(z)=\mathbb E[z^T]$. The measured input and output columns each have norm at most 4.5 by the flux range. The two frequency branches together cost at most $2×8×4.5^2=324$ in operator norm. Require a chord clearance $|1-z|\ge d$ on both sides, d = .0038 on N or .000137 on P. This is conditional on the full source spectrum. The short pulse records do not imply the gap.

Set $t=d/2$ and n to the maximum T. Take the probability of each wait T from the coefficients of

$$
 f(z)=\frac{\mathrm{tr}\left[\begin{pmatrix}1&t\\tz&z\end{pmatrix}^{n}\right]}
 {(1+t)^n+(1-t)^n}.
$$

They are nonnegative, sum to one and are symmetric under $T\mapsto n-T$. For $z=e^{2i\theta}$ the trace recurrence gives

$$
 f(z)=e^{in\theta}T_n\!\left(\frac{\cos\theta}{\sqrt{1-t^2}}\right)/
 \cosh(n\,\mathrm{atanh}\,t),
$$

with $T_n$ the Chebyshev polynomial. On the allowed arc its argument lies in [−1,1]. The total tail is at most $324/[d\cosh(n\,\mathrm{atanh}\,t)]$, below $3×10^{-8}$ in each case. The [phase inversion](positive_action.md#what-a-positive-model-must-predict) multiplies an absolute mean error ε by less than 24. Averaging T and bounding the eight by eight operator norm gives an additional $8×24(1+n/2)ε$. The table budgets include calibration in each rate and assume an exact digital comparison clock. They are sufficient precisions, far tighter than in the original short survey.

**Optimal for this specific bound.** For any real wait weights through n summing to one, the real part of $e^{-in\theta}f(e^{2i\theta})$ is a polynomial of degree at most n in $\cos\theta$, equal to one at 1. The displayed scaled Chebyshev polynomial alternates at n+1 points of the allowed interval. Improving its maximum there would force the difference to have n roots between those points and another at 1. Hence no such window beats its worst scalar residual using only this clearance. At n = 5 even this optimum exceeds .9999. Specific line weights, measured extra moments or a different estimator can reduce the duration or precision needed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.cold_cut"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_cold_cut"
~~~
