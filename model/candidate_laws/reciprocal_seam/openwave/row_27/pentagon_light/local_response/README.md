# Six local pulses predict the charged packet's first acceleration

On the [same fully enrolled Level 4 sphere](../README.md), pulse one side of face 9 at a time. Each receiving pair reads the emitting seam and its next neighbor. From those local reports, with the registered field step and c5 vacuum calibration, predict the initial inward centroid acceleration of the [six-site packet](../../../row_26/vacuum_release/cone/README.md). Open the packet calculation only after making the prediction.

| Tag charge in thirds | From the pulses | Held packet calculation | Ignoring the neighboring reading |
|---:|---:|---:|---:|
| −3 | 0.00001271132989 | 0.0000127113312 | 0.00000943369847 |
| +1 | 0.00000149905646 | 0.00000149905662 | 0.00000109068835 |
| 0 | 0 | 0 | 0 |

The neighbor matters. Discarding the interference term misses 26–27% of the charged response. The neutral tag is also a control. The table compares two calculations on one finite construction. It establishes a link from the measured local light response to this charged probe's motion in the specified field preparation. The dependence on charge, the fixed pole and the conversion from hand exposure to proper time still limit a gravitational interpretation.

Reusing the same six pulse histories also recovers [six local shares of the field energy](energy/README.md), together 2.140074 at face 9. These are readings at the probe. The [separate source measurement](../../../row_26/vacuum_release/energy/README.md) subtracts a flat reference around face 0.

[Pulse reader](response.py) · [Readings](readings.json) · [Gap certificate](gap.py) · [Finite identities](LocalPulse.lean)

## What the receivers compare

The oriented cycle is $5,13,10,57,62,50,5$. The sign and size of the unit impulse come from exchanging a vacancy and a color single. A matched omitted crossing cancels the initial field. Keep the stocks parked after the impulse. The linear mean difference starts on that seam with zero magnetic difference. Each of six launches supplies two local mean electric readings at records 0 through 2,240. Their same-seam and next-seam readings have counter division $10^{-10}$. The receipt includes sample rows and the SHA-256 of all 2,241 rows in little-endian signed 64-bit order.

Let $T_n$ propagate the electric difference. With $L=CA^{-1}C^T$ from the [specified face step](../../../../SPEC.md), $T_{-1}=T_0=I$ and $T_{n+1}=2T_n-T_{n-1}-LT_n/9$. Every $T_n$ is symmetric. On a path input $x$ of two consecutive unit crossings the record $g_n=x^TT_nx$ is the sum of the two diagonal readings plus twice the neighboring reading. Neither path has to be traversed in the timing run.

On a mode at $\lambda>0$, set $\cos\theta=1-\lambda/18$. The unit impulse response is $\cos((n+1/2)\theta)/\cos(\theta/2)$. Averaging adjacent records $2j$ and $2j-1$ gives $\cos(2j\theta)$. The [vacuum displacement](../../../row_02/dressed_charge/ECHO.md) uses $\Omega=\sqrt{\lambda(1-\lambda/36)}=3\sin\theta$. The path cost is the quadratic response of the function $1/\Omega$ on positive modes and zero on the static mode. This expression follows by projecting onto the normalized positive electric modes $CA^{-1/2}U_j/\sqrt{\lambda_j}$. The pulse reader needs no measured particle trajectory or eigenvectors.

## Finite frequency range and error

For $y=\cos^2\theta$, $M=30000$, $a_m=\binom{2m}{m}/4^m$ and $B_M=\sum_{m=0}^M a_m<200$, use

$$
P(y)=\frac{1}{3}\left(\sum_{m=0}^M a_m y^m-B_M y^{M+1}\right).
$$

The final term removes the static mode exactly. Expand $\cos^{2m}\theta$ by the binomial theorem. Retain harmonics $j\le1120$ in the basis $\cos(2j\theta)-1$, evaluated directly from the recorded pairs and $g_0$. [Lean](LocalPulse.lean) checks the paired trigonometric identity, frequency normalization, cancellation and transfer of a pointwise bound to a spectral measure of mass at most two.

The lower frequency bound uses the whole chart. For $H=C^TC-A/100$, a sparse factorization proposes a permutation and rounded unit lower triangular $U$ and diagonal $D$ on a $2^{-36}$ grid. Integer arithmetic checks that $D$ has one negative pivot and none zero. It constructs the exact residual from the permuted $H$ and $F=UDU^T$. Triangular substitution with absolute values and upward rounding bounds $\|F^{-1}\|_\infty$. The product with the residual norm is below 0.064. The entire segment from $F$ to the permuted $H$ is nonsingular by the geometric series bound. Hence $H$ has exactly one negative direction. The constant mode supplies it. All positive generalized eigenvalues exceed 0.01. The [area-weighted step bound](../../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) supplies the upper limit 9.

Thus $y\le\gamma=(1-0.01/18)^2$ off the static mode. The omitted series and endpoint correction cost at most $\gamma^{M+1}(200+1/(1-\gamma))/3$. The binomial expansion corresponds to a symmetric walk of $2m$ steps. The probability beyond harmonic $J$ is at most $2\exp(-J^2/m)$. Replacing those cosines by one costs at most $(8\cdot200/3)\exp(-J^2/(M+1))$. Together these bounds give less than $2.5\times10^{-12}$ on a two-edge path. Summed absolute filter weights are below $400/3$, giving a further $2.67\times10^{-8}$ for rounding the four electric readings entering a pair. These are analytic truncation and counter bounds for the mean signal. Computing the coefficients and field update uses floating point. The precision of the simulated mean is not a single-copy c5 measurement.

For charge $q$ and the two-hop cost $K_i$ through corner $i$, the packet law weights the corner by $\exp[-q^2 K_i/(4\kappa)]$ with $\kappa=18$. Multiply by its measured radial offset from the center, sum and divide by $-12$ for the inward acceleration. This step uses the supplied material generator and vacuum calibration. It is distinct from deducing a universal coupling to an ordinary source.

### How precise is the acceleration?

The table shows the two calculations at their output precision. The signal error gives a separate, more conservative statement. Write $\delta$ for the sum of the analytic and counter bounds above, using their [unrounded formulas](response.py). For two nonnegative costs separated by at most $\delta$, the corresponding exponentials differ by at most $q^2\delta/72$. At face 9 the six radial offsets are $(-1,-2,-1,1,2,1)\sqrt{3}/6$ in cycle order starting at owner 5. Their absolute sum is $4/\sqrt{3}$. The [centroid error theorem](LocalPulse.lean) therefore bounds the acceleration error by

$$
\frac{4}{12\sqrt{3}}\frac{q^2}{72}\delta.
$$

This gives less than $6.42\times10^{-10}$ for charge $-3$ and $7.14\times10^{-11}$ for $+1$ in face spacings per squared exchange exposure. Both signs survive these uncertainties. They cover truncation and counter rounding on ideal mean histories. A bound on floating arithmetic, physical preparation noise or the conversion to proper time would require further inputs.

## Replay

From RER run

```sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.local_response.response --verify
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/local_response
```

Use `--counts` to print all recorded rows. Check `LocalPulse.lean` in the pinned Lean environment.
