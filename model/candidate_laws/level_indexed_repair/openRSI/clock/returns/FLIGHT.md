# How far apart can 21 and 38 be?

**2b · OW-27 · Level 202, seed 1486.** At 23 the direct payment from 40 and the return via 38 reverse order under the two priorities on two late intakes. Treat those as two ties as in the [496 matched pairs](UNEQUAL.md). How much one-way optical time q between 21 and 38 is compatible with a given tolerance on the waits? Here is a ceiling that does not need the other distances or the individual registration delays.

Keep the hypotheses of the [varying-wait bound](../../../experiments/tidal_shape/registration/README.md), in particular its earlier ties, increments, nominal half-period sums, proper clocks, linear tail and unchanged handling branches. Let $E_*$ bound the **sum** of the absolute proper wait changes across both paths at each comparison. It must include every variable wait, including handling if that varies. Assume a calibration for $b>0$, $P=2L$ and a finite interval $0<x_-\le X_1\le x_+$ in the same exponential units as the flights. Put

$$
 r=e^{4bP}=X_2/X_1,\qquad C=e^{b(L+2P)}/b,\qquad K=2P e^{bP}.
$$

Then the records require

$$
 q\le \frac{e^{b E_*}-1}{2(1-e^{-bL})(r-1)}
 \max_{x\in\{x_-,x_+\}}\left[2rx+(r+1)(K+C)+\frac{2CK}{x}\right].
$$

## Proof

Use $p=d_{23,38}$, $\rho=\rho_{38,23}$ and $T=2(p+q)$ as in the bound. Keep the full difference of the constants in that proof. Since $\rho=L-h_{23}-p$,

$$
 W-f(T)=2e^{b\rho}\left[p(1-e^{-bq})+q e^{-bq}(e^{bL}-1)\right]
 \ge 2q(1-e^{-bL}).
$$

This uses only $0\le q\le L$ and $\rho\ge0$. Consequently one can replace G in the original proof by this last lower bound. Also $W=2[p+qe^{b(L-q)}]e^{b\rho}\le K$, hence $Y_W(X)\le X+K$. Substituting these estimates in the two-date inequality gives

$$
 2q(1-e^{-bL})(r-1)x\le (e^{bE_*}-1)
 [(rx+C)(x+K)+(x+C)(rx+K)]
$$

at $x=X_1$. Divide by the positive x. The resulting expression on the right is convex in x, so its maximum on the calibration interval is at an endpoint.

## What would decide the comparison?

At 21, time a prompt return from 38 on an independently calibrated optical clock. Correct for turnaround, registration and the conversion to the **nominal reciprocal** travel units used in the argument. A lower limit on q above this ceiling excludes the proposed pulse and waiting tolerance together. With uncertain $P,b$ one must use the largest ceiling over all surviving calibrations. The ceiling is informative only if smaller than the already assumed L. The archive supplies the paired orders. It supplies neither a calibrated range nor the wait tolerance, and the source strength remains open.

[Exact controls](unequal.py) use $b=\ln 2$ and $L=4$. They compare the required endpoint correction with the new lower bound, over a bracket containing the nominal first comparison. At zero length the bound vanishes. These checks use supplied parameters.
