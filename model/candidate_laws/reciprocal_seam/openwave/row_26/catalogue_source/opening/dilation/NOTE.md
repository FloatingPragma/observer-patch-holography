# What do the same waits say about area?

**On the balanced preparation the field clock charges about 0.00549729 units per attempt. Its response to a fractional enlargement of all face weights is about −0.00654450.** These are predictions from the local return phases. They are different quantities even when the conserved field quadratic balances. The enlargement is a virtual test of the update rule. An independently measured change of proper area at fixed volume remains open.

[Phase records and bounds](readings.json) · [Replay](read.py) · [Spectral and boundary controls](test_dilation.py) · [Three-wait proof and work controls](../../stress/NOTE.md) · [Area derivative on a regular chart](../../../vacuum_release/retarded/cold/region/disk/causal/shell/stress/NOTE.md)

Use the [ordinary opening](../NOTE.md) and its [coherent inverse on calibration copies](../PHASE.md) in release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Partners 1360103518 and 1360103513 use five waits. Partners 1360241572 and 1360241575 use seven. The contacts come from the archive. The preparations and the phases are calculated. Retain both outcomes. The unit is work per attempt at transfer probability one half with $h=1/3$, $\kappa=18$ and the additive positive mode angles in the three-wait proof.

## A clock and a virtual strain from one set of phases

Write $X=C A^{-1} C^\top/36$ for the known face operator, $e$ for the positive unit seam and $\mu_j=e^\top X^j e$. The spectral variable $x=\sin^2(\theta/2)$ lies in $[0,1/4]$ by the [native bound](../../broadcast/NOTE.md). The [phase formula](../PHASE.md) and the sine recurrence give

$$
 \phi_n-n\phi_1=-\frac1{12}\sum_{j=1}^{n-1}(-4)^j {n+j\choose 2j+1}\mu_j .
$$

Indeed the coefficients expand $\sin(n\theta)/\sin\theta=U_{n-1}(1-2x)$ and the constant term $n$ cancels. The leading coefficient never vanishes. Each additional wait gives one more moment. This uses the transfer of three units and a stationary background. It removes any linear phase price. To get the **total** work add back the measured $-3\phi_1/2$ with the stated stationary price convention.

The correction for the generator of the clock uses the function

$$
 f(x)=\frac{\theta}{\sin\theta}=
 \int_0^1\frac{ds}{1-(1-s^2)x}=
 \sum_{j\ge0}\frac{4^j x^j}{(2j+1){2j\choose j}}.
$$

This follows by elementary integration and expansion on the bounded spectrum. Scale the area matrix to $(1+\epsilon)A$ keeping incidence, initial electric displacement, stationary gradient, clock and action units fixed. Subtract the blank at each setting. With zero initial magnetic mean the projected quadratic work of a unit seam is independent of this common scaling, and $X$ scales by $(1+\epsilon)^{-1}$. Averaging the two outcomes gives

$$
 W_C-W_Q=\frac18 e^\top[f(X)-I]e,\qquad
 P=-\partial_\epsilon W_C(0)=\frac18e^\top X f'(X)e .
$$

| Pair | $W_C-W_Q$ | $P$ |
|---|---:|---:|
| 38077–38078 | 0.0033829704876 to 0.0033830219503 | 0.0039661786663 to 0.0039664783078 |
| 77348–77458 | 0.0054972879137 to 0.0054972879328 | 0.0065445031211 to 0.0065445032791 |

There is a positive local decomposition. For a fractional change of just face $i$ put $D_i=C_i C_i^\top/(36A_i)$ and $R_s=(I-(1-s^2)X)^{-1}$. Differentiating the inverse gives $P_i=\int_0^1(1-s^2)e^\top R_s D_i R_s e\,ds/8$. Each term is nonnegative and an incident face contributes strictly by continuity near $s=1$. Summing recovers $P$. The scalar waits determine the sum within the bounds above. Resolving individual faces requires more geometry. This response is common to all voltages in a panel. It therefore misses the [voltage and opening correlation](../../stress/NOTE.md) that changes the measured work at fixed pulse statistics.

## How the finite bounds work

The replay computes $X^j e$ only while every nonzero input touches two known complete faces. One multiplication gives both $\mu_{2j-1}$ and $\mu_{2j}$ by a cross product and a squared norm. It checks those multiplications on the Collider, predicts the waits, then reconstructs the moments from the phases. No exterior face needs to be guessed. Two finite matrix extensions give the same listed phases and different next phases. Removing observed boundary seams already changes the last listed phase. These matrix controls check sensitivity to truncation.

For moments through order $2d$, form a monic degree-$d$ polynomial $q$ orthogonal to lower powers for the measure $(x-b)d\nu$ where $\nu$ is the unit seam spectral measure and $b=0$ or $1/4$. Multiplying the measure by minus one at the upper endpoint makes no difference to the equations. Exact root counts check that the $d$ roots lie strictly inside. Truncate the two series at degree 24, then take their polynomial remainder modulo $(x-b)q(x)^2$. The remainder interpolates the value at $b$ and the values and slopes at all roots. The Hermite error has the sign of $x-b$ because every derivative of the truncated series is nonnegative. Thus the two remainders bound the truncated price using just the available moments. Add to the upper polynomial the tail $1/(3\cdot 4^{24})$ for $f-1$ or $76/(9\cdot4^{24})$ for $xf'$ before dividing by eight. Both follow by bounding each original series coefficient by one.

These intervals concern exact model phases. Freeze the two polynomials at the calibrated values. Inverting the triangular relation is linear in the measured phases. The replay sums the absolute coefficients, with each phase including the first allowed to vary independently. For individual angular errors at most $u$, enlarge the correction bounds by $2.62u$ at each end and the response bounds by $8.38u$. For total clock work allow another $1.5u$. Each phase has magnitude below one radian here. The [one-wait visibility bound](../PHASE.md) and $1-\cos(n\theta)\le n^2(1-\cos\theta)$ give visibility above 0.09 through seven waits. No experimental sample precision is claimed.

From RER with the mounted release and the adjacent Collider run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.opening.dilation
python3 -B -m "$m.read" --full --verify
python3 -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$(printf %s "$m" | tr . /)"
~~~

Omit the full flag for the pinned records alone. The bounds use rational arithmetic and the mathematical argument above. The Lean checks in the three-wait study cover its scalar inequalities.
