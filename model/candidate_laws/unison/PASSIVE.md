# 2a · Hearing the wave during the repairs

**One stopped history suffices for these finite tests.** Homes 0 and the last home can compare their copies of the signed journal after settlement. They count each pass by three local load entries per home and the corresponding opening, rate and closing reports. The largest history has 220 passes. Every answer below was generated within those passes.

[Reader](passive.py) · [Measurements and hashes](passive.json) · [Inputs](records/) · [Field implication](FIELD.md)

Run `python -m model.candidate_laws.unison.passive` from the repository root. The reader checks both local copies of every transfer, the pointer comparison, continuity and the stopping pass. It shares [linear algebra and Fourier routines](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/native_monitor.py) with a separate Chime II analysis. It reads no Chime II data, simulator variables or seeds. The spatial incidence, orientation and relative pointer normalizations are supplied.

## Predict raw peaks on unused modes

Project the combined opening $Y=(lo+hi)/2$ and closing $Z$ onto $Bv/\sqrt k$ for each positive eigenpair $(k,v)$ of $B^TB$. Project rate onto $v$. Call the results $x,z,p$. Let $J$ be the actual lower-home gain at each comparison and $F=JBv$ in row notation. The current opening and preceding closing measure the same position independently. On modes $k\ge6$ solve the [passive score](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/NATIVE_MONITOR.md) replacing $p_{t-1}-p_t$ by $p_{t-1}-p_t+F_t$. The specified gain coefficient is one. No value of $h$ is supplied.

On each held eigenspace $0<k<6$ find the highest nonzero Fourier power over the full Nyquist band, summed over $x,z,\sqrt2 p$ and all members. **No gain subtraction or predicted frequency enters these spectra.** Compare the peaks with $2\arcsin(h\sqrt k/2)$ radians per pass, the same prediction after permuting pass order, and an alternative proportional to $k$ fitted by least squares to the held peaks themselves.

| Homes | Passes | Fitted $h$ | Held shells | Mean absolute error in bins | Shuffled | Fitted quadratic |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 6 | 0.35113 | 1 | 0.378 | 2.378 | 0.000 |
| 80 | 61 | 0.33385 | 4 | 0.384 | 14.652 | 0.616 |
| 320 | 65 | 0.33415 | 17 | 0.310 | 7.942 | 1.057 |
| 1,280 | 220 | 0.33315 ± 0.00047 | 67 | 0.264 | 29.628 | 3.401 |

All 67 peaks on the largest history fall within one bin, 0.02856 radians per pass. The seven shells with $k<1$ give 0.213 bins against 1.413 for the fitted quadratic. The 20-home receipt resolves too little to discriminate the models.

## Does repair itself matter?

On the largest receipt 13,030 signed transfers are nonzero. Start a predictor at zero and propagate the actual gains with the training estimate and $d=h\sqrt k$. Use $q_0=0$, $u_0=F_0$, $q_{t+1}=q_t+du_t$ and $u_{t+1}=u_t-dq_{t+1}+F_{t+1}$. The held mean of $(x-q)^2+(p-u)^2$ is **58.96**, rising to 71.79 with gains omitted and 106.21 with signs reversed. Regressing $(x,p)$ on this prediction gives amplitude 1.094 ± 0.088. Moving $h$ one training error either way gives 1.075 and 1.099. Regressing $p_t-p_{t-1}+d(x_t+z_{t-1})/2$ on $F_t$ gives 0.934 ± 0.055. The 20-home forecast fails, scoring 25.09 against 24.09 without transfers.

Two further controls use the [raw identities](FIELD.md#two-independent-controls-on-the-transport).

* **Drift.** Half the mean squared repeat difference gives noise variance 11.990. The separate split contrast $\langle(lo-hi)^2\rangle/4$ gives $V=11.979$. The ratio $\sum\sqrt{k}(z-x)p/\sum k(p^2-V/2)$ on held modes gives $h=0.33532\pm0.00199$. This calibration needs no transfer dictionary.
* **Natural randomization.** On the 220 seams last at both homes, let $g=B^Te$ for seam unit vector $e$ and $\sigma=\mathrm{sign}(lo-hi)$. Include each active comparison according to its incoming total, without selection on later passes. Average $2\sigma g^TP/\|g\|^2$ and $2\sigma (Z-Y)_e/\|g\|^2$. On 2,808 odd totals the two readings are **1.025 ± 0.205** and **0.388 ± 0.124**, predicted 1 and $h$. On 45,592 even totals the sign has no allocation effect. The readings are −0.028 ± 0.055 and −0.012 ± 0.027, predicted zero. The conditional identities hold before the sign is drawn. A stopped ratio need not be exactly unbiased.

## Measure the transport before comparing with the formula

On the longest receipt estimate the rate-to-position coefficient $b_r$ separately for each held shell. Use the raw columns $((x_t+z_{t-1})/2,p_t,F_{t+1},\ldots,F_{t+r-1})$ to predict $z_{t+r-1}$ over every available window. In the normal equations divided by row count subtract $V/2$ on the first two diagonal entries. This removes their independent imprecisions. Eliminate the later gains by least squares. The coefficient of $p_t$ divided by $\sqrt k$ estimates $b_r$. The moment equations have zero mean residual score at the true coefficients because the future recoils and final imprecision are independent of each initial pair and the load history. This fit uses no $h$ or wave recurrence. The smallest corrected two-column eigenvalue over all comparisons is 0.796.

Only then compare with $\sin(r\theta)/\sqrt{k(1-h^2k/4)}$ using the training $h$. At 1, 2, 4, 8 and 16 passes the root mean square errors are 0.109, 0.121, 0.127, 0.209 and 0.156 against 0.370, 0.558, 0.555, 0.565 and 0.710 for zero transfer. Individual shells can miss badly. The lowest at eight passes gives 1.239 against 2.460.

Quoted errors are descriptive standard errors from scores grouped by eigenspace, or by active pass for natural randomization. They omit shared calibration uncertainty and finite ratio bias. These checks establish finite responses on a supplied two-dimensional chart. Raw wave power includes thermal noise and recoil. The [centred field argument](FIELD.md) separately supplies the conditional limit, canonical ordering and conversion from counts. A classical Gaussian process reproduces the passive statistics.
