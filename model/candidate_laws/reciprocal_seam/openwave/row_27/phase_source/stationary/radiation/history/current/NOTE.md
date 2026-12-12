# A clock and a local current recover the moving pulse's moment

**The earlier clock measures one part of the transport moment.** Adding the signed change of the ordinary work moment fixes its age dependence. For these two pulses the charge hands and one magnetic square suffice to recover the remaining term exactly in ideal means, even with the launch sign hidden.

[Clock replay](read.py) · [Results](readings.json) · [Checks](test_current_history.py) · [Lean bounds](Current.lean) · [Hand and light experiment](../NOTE.md) · [Transport identity](../../../../../../row_26/vacuum_release/retarded/cold/region/disk/causal/moment/NOTE.md)

## One set of observers

Use the same period-384 regular chart, closed tour or smooth launch, blank, c3 pairing and c6 counts as the [two causal disks](../../../../../../row_26/vacuum_release/retarded/cold/region/disk/causal/NOTE.md). A keeps the source sign private. Face neighbours at each seam compare the hands at age $n$ on matched copies. On separate copies they record the outward currents through age $n-1$. As in the transport experiment use products of displacements obtained as symmetrized second moments above blank. All measurements are simulation predictions. No pulse label from one trial is attached to a different measurement.

Let $H=C^\top C$, $h=1/3$, $\kappa=18$ and $Q=4$. For a signed source displacement put $U_n=-h\sum_{j<n}z_j$, so $B_n=HU_n$. Let $g=CU_n$ use forward differences on the three face directions $(1,0),(0,1),(1,-1)$. From the [charge hand](../NOTE.md#what-a-charged-hand-retains), with $\phi_e$ the angle on occupied copies and $\phi^0_e$ on blank,
$$
 r_e=\tan\phi_e/\tan\phi^0_e=\cos(Qg_e/\kappa),\qquad
 D_n=\frac{\kappa^2}{72 Q^2}\sum_e\arccos^2 r_e
     =\frac{\|g\|^2}{72}=\frac{M_2(n)}6.
$$
At a known nonzero occupancy $p$ the tangent ratio is $1-p+p r_e$, so one can also recover $r_e$ from a mixture. This reads one local hand per copy. It avoids multiplying incompatible electric reports at different ages. The factor $1/6$ is $h\kappa/36$ in this calibration.

## A local bound before resolving relative signs

Write $A_n=(I_n+I_{n-1})/2-I_0$ for the centred change from the [signed currents](../../../../../../row_26/vacuum_release/retarded/cold/region/disk/causal/moment/NOTE.md#derivation-from-the-signed-currents). Sum all earlier increments and take half the last increment. The corrected change is $A_n+Z_n$, where
$$
 Z_n=\frac1{36}\sum_k (1-3v_k^2)(1-\lambda_k/18)
                \sum_{j=1}^3 |\widehat g_j(k)|^2 .
$$
Here $\lambda$ is the triangular stiffness, $v^2$ the group speed squared and the Fourier transform is unitary. The constant mode of a difference is zero. For $\lambda>0$, with $P$ the product of the three squared half-angle sines,
$$
 36\lambda(1-\lambda/36)v^2=6\lambda-3\lambda^2/4+16P,
 \quad 0\le1728P\le\lambda^3,\quad \lambda\le9 .
$$
The [finite inequality](Current.lean) gives
$$
 \frac12+\frac{\lambda}{48}(1-\lambda/9)
 \le (1-3v^2)(1-\lambda/18)
 \le \frac12+\frac{\lambda}{48}(1-7\lambda/108).
$$
Since $\lambda\sum_j|\widehat g_j|^2=|\widehat B|^2$, two local flux readings then suffice to bound the discrepancy,
$$
 D_n+\frac{\|B\|^2-\|CB\|^2/9}{1728}
 \le Z_n\le
 D_n+\frac{\|B\|^2-7\|CB\|^2/108}{1728}.
$$
These use the excess of face squares and of adjacent difference squares. Even without them $D_n\le Z_n\le25D_n/21$ by the [previous upper bound](../../../../../../row_26/vacuum_release/retarded/cold/region/disk/causal/moment/NOTE.md#one-comparison-suffices-to-determine-the-sign). At the first count both launches give $A_1<0$ and $A_1+D_1>0$. In the smooth wave limit the excess over $D_n$ is lower order than the moment. The current term remains essential.

## Recover the signs without opening the source label

For any oriented triangle the three differences $x,y,z$ sum to zero, hence $2xy=z^2-x^2-y^2$. The measured magnitudes therefore fix every pair sign with both members nonzero. Explicitly let $a,b,d$ be the three forward differences at address $X$, with the first two basis steps $u,v$. The two triangle equations are
$$
 a(X)=b(X)+d(X+v),\qquad a(X+v)=b(X+u)+d(X+v).
$$
Propagate relative signs through all such pairs. The first tour at age one has a single connected set. Every other positive age tested has two. In that case compute the two separate divergences $x,y$ at face $(1,0)$ with arbitrarily chosen signs on each set. The measured excess $B(1,0)^2$ selects $(x+y)^2$ or $(x-y)^2$, separated by $4|xy|$. The smallest gap in the receipt exceeds 0.0508 raw flux squared. The remaining common reversal cancels from $Z_n$. A source with more sets or zero divergence at this comparison would require additional information.

A control gives the same hand magnitudes for two valid streams. Set $U=1$ on the central face and its six neighbours, zero outside, then add $+1/2$ or $-1/2$ to the centre. The two flux squares differ by 6 and the filtered corrections differ. A second control opens the sign on separate calibration shots and differences the two order quadratures measured at a quarter turn. Combining the sine so obtained with $r_e$ recovers $g_e$ by the signed angle. The receipt labels this check **total** and the hidden-sign result **blind**. Reversing all signs leaves the result fixed. Assigning all magnitudes the same sign loses information.

**Resolution.** The [integer test](test_current_history.py) checks both triangle orientations and distinguishes exact zeros from small differences. For the tour, $3\cdot9^{n-1}g$ is integral and a unit entry occurs at every positive age. At age six the smallest nonzero deficit $1-r_e$ is $7.86824\times10^{-13}$. The code puts the zero threshold at $3.93\times10^{-13}$. Absolute ratio error below $3.9\times10^{-13}$ suffices for this zero classification, with a further factor $p$ in the raw mixed ratio. For smooth ages one and two the test encloses the square roots by adjacent integers after scaling by $10^8$, and proves zeros by comparing coefficients of each radicand. Every nonzero magnitude exceeds 0.0002. Both launches have $|g_e|<1$, so there is no turn ambiguity. These are ideal-mean controls. Finite shots must also resolve the triangle products, divergence comparison and propagated errors in the moment.

## What is established

| Launch | Age | $A_n$ | $D_n$ | With two local flux squares | Hidden-sign result | Two entropy estimates |
|---|---:|---:|---:|---:|---:|---:|
| Tour | 1 | −0.008230 | 0.009259 | 0.001500–0.002429 | 0.001800 | 0.002386, 0.002462 |
| Tour | 6 | 0.057344 | 0.006762 | 0.064584–0.065008 | 0.064783 | 0.085189, 0.088324 |
| Smooth | 1 | −0.022432 | 0.168849 | 0.152190–0.152612 | 0.152494 | 0.157272, 0.158547 |
| Smooth | 2 | −0.016733 | 0.605726 | 0.608972–0.610351 | 0.609974 | 0.629011, 0.634148 |

The instrument supplies the magnetic term in the finite transport identity $A_n+Z_n=n^2\sum W_k v_k^2$. The comparison with the independent entropy estimates is made afterwards. Both smooth second-age estimates exceed even the upper local bound. The limiting identification with the radial entropy change comes from the wave argument. The finite clock measures an endpoint response to electric history. It gives neither an absolute proper-volume unit nor a universal slowing of observers' clocks.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.history.current
python3 -B -W error -m "$m.read" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/radiation/history/current
f="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/radiation/history/current/Current.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
