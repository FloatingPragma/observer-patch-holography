# 2a · What is visible while the comparisons are still running?

**A moving wave is visible before any release or extra probe.** On the 1,280-home Chime II receipt, the 67 held-out spatial frequencies all peak within one native Fourier bin of the passive wave prediction. **This evidence starts after the load repair has settled.** Chime II then runs 448 prescribed comparison rounds. These readings cannot establish a wave in the preceding load journal.

[Independent reader](native_monitor.py) · [Measurements, controls and array hashes](native_monitor.json) · [Preserved records](records/) · [Instrument](meters.py)

Run `python -I model/candidate_laws/chime_v2/native_monitor.py` from the repository root. The reader imports no simulator. It uses the enrolled triangle addresses in `home.json`, the count prefix of `home_writes` and only `edge` and `rate` from `meter.npz`. It checks the count on every home including receivers 0 and 19. The common clock here is their matched count of completed comparison rounds. The hashes cover contiguous array bytes. No seed, initial gain, total occupation ticket, terminal probe, kick, free interval or final state is used.

## A passive forecast

Use the supplied incidence and area convention of [Chime](../chime/memory.py). For each positive eigenpair $(k,v)$ of $B^TB$, project both edge reports onto $Bv/\sqrt k$ and the rate onto $v$. Write the opening, closing and rate answers as $x_t,z_t,p_t$. In the Gaussian output law the first two measure $X_t,X_{t+1}$, with $X=\sqrt k$ times the position, while the rate measures the intermediate momentum $P_t$. The observed repeat $x_t-z_{t-1}$ cancels position exactly. Half its mean square estimates edge noise variance $1/s$.

Denote $d=h\sqrt k$. The two independent recoil increments have variance $sk/2$ apiece. The sampled variables obey

$$
X_{t+1}=X_t+dP_t+u_t,\qquad
P_{t+1}=P_t-dX_{t+1}+w_{t+1}.
$$

Opening and previous closing imprecision are independent of both recoil and rate imprecision. Hence the following score has expectation zero at the true $h$.

$$
\sum_{t,k}\left[(p_{t-1}-p_t)\sqrt{k}(x_t+z_{t-1})/2-hk x_t z_{t-1}\right].
$$

Solve using $k\ge6$ only. The quoted uncertainty is the empirical standard error from the summed score per eigenspace divided by the absolute derivative, with the usual cluster count correction. This keeps every overlapping time pair together. It is descriptive with few independent shells. No phase or noise constant is supplied to this fit.

On $0<k<6$ predict the frequency $2\arcsin(h\sqrt{k}/2)$ radians per count from the deterministic two by two transfer matrix. Independently find the largest nonzero Fourier bin across the **entire** Nyquist band of each shell, adding powers of $x,z,\sqrt2 p$ over its members. Rounding eigenvalues to eight decimals groups degeneracies. No frequency filter, template subtraction or zero padding enters the peak finder. The controls use a common random permutation of counts and a frequency proportional to $k$ with its slope fitted directly to the test peaks.

| Homes | Counts | Fitted $h$ | Held shells | Mean error in bins | Shuffled | Fitted quadratic |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 4 | 0.4341 | 1 | 0.483 | 0.483 | 0.000 |
| 80 | 20 | 0.3365 | 4 | 0.276 | 3.412 | 0.434 |
| 320 | 96 | 0.3284 | 17 | 0.268 | 14.393 | 1.333 |
| 1,280 | 448 | 0.33339 ± 0.00086 | 67 | 0.252 | 71.416 | 6.758 |

The smallest experiment is unresolved. The largest gives one bin per 0.0140 radians per count. Its seven longest shells with $k<1$ have mean error 0.276 bins against 2.737 for the fitted quadratic. The two-dimensional spatial chart comes from enrollment. Away from the twelve exceptional vertices its triangular-plane symbol is $k=3a^2|q|^2/2+O(a^4|q|^4)$ at lattice spacing $a$. Thus the leading dispersion is linear, with the count converted to time by $h\sqrt{3/2}\,a$ in speed-one units. The finite spectrum tests that dispersion on a compact mesh. Inferring an infinite flat continuum requires a separate limit.

## A covariance check and its limitation

For $U=(X,P)$ and $M$ with unit diagonal and off-diagonals $d/2$, the noise-free transfer preserves $U^TMU$ and rotates by $\theta=2\arcsin(d/2)$ in this norm. Thus

$$
E[U_{t+r}^TM U_t]=\cos(r\theta)E[U_t^TMU_t],\qquad
E[U_{t+1}^TMU_{t+1}-U_t^TMU_t]=sk.
$$

For distinct counts insert the mean of the two position repeats and the observed rate. For equal counts use the product of the repeats and subtract half the estimated edge noise variance from rate power, using the specified rate noise ratio. Sum over eligible pairs and held modes and divide by the equal-count sum. At 1, 4, 8 and 16 counts the 1,280-home readings give 0.768, −0.811, 0.537 and 0.355. The wave prediction gives 0.766, −0.815, 0.537 and 0.359. A frozen comparison gives 1 at each lag. These overlapping estimates share data. They are raw second moments, including any displacement. Across all positive modes the mean quadratic reading rises by 81.22 from the first quarter to the last, versus 84.07 expected. The raw process heats. It cannot be read as a stationary vacuum.

## What can be derived for centred readings

In the ideal Gaussian law, condition only on the monitored history **before** an opening at count $m-r$, together with the load preparation, marginalizing over the opening number ticket. Use its conditional mean to centre both that opening and the closing $r$ rounds later. Leave the intervening reports unconditioned. The intervening dynamics are a free transfer plus independent zero-mean recoil. Every recoil and the second imprecision are independent of the first position and first imprecision. The first imprecision has no correlation with the later position. Therefore the conditional cross product in expectation is exactly the symmetrized free position correlation times $k$. For two different modes use the corresponding two factors of $\sqrt k$. At equal times use the two repeats with a cut before both and account for their common position. The cross identity gives no such equality for the late variance, which includes accumulated recoil.

The covariance argument in [MIXED](MIXED.md) still contracts with $m-r$ rounds for $r=O(2^L)$ because $(m-r)s\sqrt{k_1}$ diverges. The same rotation bound and the two limits in [FIELD](../chime/FIELD.md) therefore transfer the **symmetrized** free kernel to these centred cross comparisons. This is an ensemble implication of the specified meter, distinct from the raw spectral test above. No terminal probes are needed for this implication. The passive records leave a classical Gaussian account viable. The canonical algebra supplies quantum ordering, and no independent measurement here identifies that commutator or a physical clock in 3+1 dimensions.
