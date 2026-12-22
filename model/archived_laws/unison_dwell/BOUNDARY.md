# Which parts of the signal share a clock?

**2a · Eight further Counter settlements.** A receiver can resolve the local clock pattern separately in the position changes, the rate changes and the private signs. The readings permit one common amplitude. They do not force identical amplitudes. The proposed curvature correction remains unresolved in this comparison.

[Protocol fixed before these eight trials](BOUNDARY_PLAN.md) · [Recordings](repeat/) · [Manifest](repeat.json) · [Reader](boundary.py) · [All scores](boundary.json) · [Tests](test_boundary.py) · [Position likelihood on the earlier eight](POSITIONS.md)

## Preparation and results

Each sphere began with the usual random loads and independent preparations. Each stopped with no launch, without a cut on duration. Home 0 and home 79 or 319 agree on the active commitments. The eight add 322 active writes per origin summed across runs, 209 strict repairs, 160 disjoint write pairs and 11,180 hand signs. All eight are distinct from the earlier Counter sample. The model remains the [same instrument](MEMORY.md).

At every write compare the recorded local share d with its area mean m. A local amplitude a means \(m+a(d-m)\). The counter always updates from the actual earlier rate reports. A zero amplitude retains the changing mean. For a whole coefficient or the neighbour term zero deletes that contribution. The neighbour test fixes the diagonal of the restoring matrix. The curvature multiplier acts only on its diagonal \(Ld/4\) correction. The extra squared frequency adds \(bD\) to the restoring matrix.

The entries are **log evidence against the setting**. Higher positive values count against it. Each row tests one change at a time. The nominal value is 1 except for the extra squared frequency, where it is 0. The new sample is the primary test. Entries in the last two columns are the surviving **grid points** in steps of 0.025, including the listed endpoints. An isolated 1 says nothing about the interval to its neighbours.

| Coefficient | At 0 | At 1 | Factor 20 | Factor 160 |
|---|---:|---:|---|---|
| Neighbour coupling | 309.71 | 0.16 | 0.950–1 | 0.950–1.025 |
| Entire restoring matrix | 17580.72 | −0.71 | 1 | 1 |
| Local amplitude in rate change | 7.50 | −0.58 | 0.300–1.475 | 0.150–1.625 |
| Curvature correction | −0.42 | −0.52 | −1–2 | −1–2 |
| Extra squared frequency | −0.45 | 285.64 | 0–0.125 | 0–0.150 |
| Entire drift | 13044.06 | −0.47 | 1 | 1 |
| Local amplitude in position change | 24.76 | −0.15 | 0.725–1.575 | 0.625–1.700 |
| Local amplitude in hand phases | 17.67 | 0 | 0.550–1.300 | 0.425–1.400 |

At factor 160 the common-amplitude intersection is **0.625 through 1.400**. The rate equation cancels the intervening position, whatever predictable drift produced it. The drift equation cancels the momentum, whatever preceding kicks produced it. The hand likelihood conditions on the rates. Thus those three tests still apply when the local amplitude changes in all three places. The same reasoning permits three different amplitudes. The other rows assume the stated nuisance parameters. There is no joint estimate of all eight coefficients.

Power depends on the panel. At zero local amplitude the new 80-home rate, drift and hand log scores are 0.21, 2.12 and 3.23. For the four 320-home trials they are 6.36, 18.23 and 14.43. The earlier eight pooled values are 11.15, 13.35 and 21.25. Level and development splits are descriptive. The exact frequency 0.525 previously [selected on the smaller spheres](COUNTER.md) would add 0.275625 in squared units. This reader also disfavors sizeable extra gaps. Small gaps and other dispersions remain possible.

## Two observations of the same boundary

Let \(B=(G;m_{\rm pin} I)\) stack the weighted gradient and pin, \(K_0=B^TB\), \(D_j=\operatorname{diag}(d_j)\) and \(K_j\) the [proposed restoring matrix](COUNTER_BOUND.md). The closing readings on write j and opening readings on j+1 both measure the same position argument. Use the opening **mean** of lo and hi. The contrast has already fixed the allocation. Apply \(K_0^{-1}B^T\) to each stacked set of reports. This gives
\(z_j^c=x_{j+1}+\nu_j^c,\ z_j^o=x_j+\nu_j^o\)
with independent errors of covariance \(C=K_0^{-1}/s\).

Conditional on the load path, all 44,148 coordinates of the whitened differences across adjacent boundaries have independent standard normal errors. This uses the independence of the report imprecisions and conjugate recoils. No position outcomes operate the controller. The measured quadratic sum is 43,996.67 (two-sided chi-square tail 0.612). The difference test would detect an error in the duplicate-read noise or timing. Agreement alone cannot identify the underlying wave equation.

Write \(r_j=p_j+\epsilon_j\) for the rate immediately before drift. The load kick is \(F_j=G^TJ_j\). For the drift use

\[
 R_j=z_j^c-z_j^o-hD_j r_j .
\]

Under the proposed calibration this equals the drift recoil plus the two position errors with opposite signs, less \(hD_j\epsilon_j\). Its conditional covariance is \(sI/2+2C+h^2D_j^2/(2s)\). To test a change with derivative \(D'_j\), take w in the direction of \(D'_j\) times the preceding rate, corrected for the intervening kicks using the previous closing read and present transfer. On the first write use just the transfer. This predictor's quality affects power only. It uses no current pointer errors. Use every write.

On disjoint pairs put \(M_j=h(K_j+K_{j+1})/2\) and use

\[
 R_j=r_{j+1}-r_j-F_{j+1}+M_j z^o_{j+1}.
\]

The hidden positions cancel. What remains is \(\epsilon_{j+1}-\epsilon_j\), two kick recoils and \(M_j\nu^o_{j+1}\). Choose w in the direction of \(K'_j z_j^c\), where prime denotes the derivative for the tested coefficient. In both comparisons normalize the direction to unit length, setting it to zero for norm below \(10^{-12}\).

**Adaptive variance.** The paired variance term used in the exponential test is

\[
 V_j=w^T(I/s+sK_0/2+M_j C M_j^T)w .
\]

The last term is random since the next share uses the current rate. A normal approximation conditional on the complete sequence of shares could bias the result. Instead, before revealing the current rate error one can expose the current momentum, drift recoil and closing position report. They are independent of this error, conditional on the past and the load path. The closing read precedes the independent closing recoil in the probability calculation. Thus w is fixed. For each fixed current rate error the next opening error is independent and Gaussian. Integrate its exponential first. This cancels the random variance term exactly. Integrating the rate errors and the two independent recoils cancels the other terms. No assumption about a distribution of the unseen input wave is needed in these residual tests.

## Error accounting

Let \(S=\sum w^TR_j\) and \(V=\sum V_j\), using the appropriate drift or paired formula. For each real u the mean of \(\exp(uS-u^2V/2)\) under that coefficient is one, by iterating the preceding calculation. The load path sets the available windows and is exogenous. Mixing u with a centred normal of precision 256 gives log evidence

\[
 \log E=\tfrac12[S^2/(256+V)-\log(1+V/256)] .
\]

The JSON gives the linear polynomial for S and quadratic for V in displacement from the nominal coefficient. For hands use the actual sign sequence, with the [two axes and resets](../unison/versions.py). The ratio of the sign probability at unit amplitude to its probability at the candidate has mean at most one under that candidate. Zero probabilities can give strict inequality. The tests reuse data. There is no multiplication of their scores.

For a specified true setting Markov's inequality bounds the probability of a factor of 20 by 0.05. Inverting gives a retained set on the stated grid. At 160 the union bound across eight planned pooled tests is at most 0.05 when their respective nulls hold. This supplies no blanket guarantee for the other experiments, changed nuisance models or a subsequent search for a coefficient.

**2b · Interpretation.** The clocks are the actual rotating hands and matched active writes. The response and phase share were put in the model. The receiver has evidence for the spatial variation in their calibrated readings. Neither the [first arrival](ARRIVAL.md) nor these residuals establish a physical proper time, universal matter response, transverse ruler or spacetime curvature. The [local continuum result](PATCH.md) concerns an opening scale on which the share approaches one.
