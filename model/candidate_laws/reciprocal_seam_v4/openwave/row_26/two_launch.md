# Two launch angles leave every arrival angle for a check

**Four landing azimuths suffice under two local entropy bounds.** The [three-rim comparison](three_rims.md) can replace the interior track and endpoint sine by a second launch. The new implication uses the same empty collar and a specific finite boost. The azimuths are conditional forecasts. No v4 survey has yet obtained these four responses on the weighed source.

[Monotonicity proof](TwoLaunch.lean) · [Coefficients](two_launch.py) · [Control numbers](two_launch.json) · [Direct ray checks](test_two_launch.py)

## 2a · What to record

Use the [compact pulse](pulse_curve.md) and blank. D weighs the energy E and C checks the entropy differences. Fix the physical area coefficient η independently and predict \(T=E/(4\eta)\). Inner, Middle and Outer independently identify fixed areal radii \(u=1/4,w=3/8,v=1/2\). Inner sends tagged outward rays at fixed sines \(1/3,1/2\) to its radial direction. Each receiving ring records the landing azimuth from Inner's axis in a common oriented plane. Allow the receiving location to change, retain losses and ambiguous hits, and repeat on matched copies if a detector disturbs passage. Assume calibrated directions, common static spherical geometry on each trial and direct, nonturning null geodesics. In the [prepared window](../row_27/pulse_window.md) both one-way blank flights fit, taking .301666 and .312578 in central static units. Empty material alone does not establish stationarity.

Write \(\delta\Phi_j\) for the **right derivative** of the azimuth increment over each band at fixed launch. Use the second landing minus the first for the outer band. Put \(\beta_1=1/135,\ \beta_2=1/60\). Compute \(P=(K\delta\Phi_1/\sqrt{\beta_1}-\delta\Phi_2/\sqrt{\beta_2})/Z\) on each band. The weights use only reference calibration.

| Band | K | Z | Predicted \(\delta\Phi_1/T\) | Predicted \(\delta\Phi_2/T\) |
|---|---:|---:|---:|---:|
| Inner | 1.3731658953 | 1.8022059511 | .51441155 | .82689481 |
| Outer | 1.1301542585 | .2712159315 | .25173924 | .39174244 |

Under the hypotheses below it suffices that **\(P_{uw}\ge T,\ P_{wv}\le T\)**. These two inequalities force \(m=D=T\) everywhere, hence the extra inward acceleration \(T/r^2\) on free release. The independently calibrated source and area gain, shared geometry for light and free motion, and both local ceilings remain physical premises.

## 2b · Why the two tests meet

Use the notation and [local small-ball hypotheses](three_rims.md) there, including negligible leading matter term, fixed proper volumes and controlled remainders. Set \(q^2=1-r^2,\ C=1/(rq^2)\), with unit reference horizon. Normalize \(N(u)=q_u\) on each arm. Write
\[
 \mu=m-T,\quad k=\delta\log N-(C(u)-C)T,\quad h=k+C\mu .
\]
Then \(h(u)=C(u)\mu(u)\) and \(D-m=r^2q^2(h'-C\mu')\). The one-sided bounds \(b_n,b_U\le0\) on the whole empty band at rest and at \(U=\sqrt{10}\,n+3e_r\) give
\[
 \mu'\ge0,\qquad h'\ge-C\mu'/9 .
\]
Thus on either interval \([l,d]\), with \(g=C(l)/9\), both \(X=h+g\mu\) and \(\mu\) are nondecreasing since C decreases. No sign of \(D-T\) has been assumed.

For fixed impact \(\sqrt{\beta_j}\) the azimuth integrand is
\(\sqrt{\beta_j}N/(r^2\sqrt F\sqrt{1-\beta_j N^2/r^2})\).
Set \(c_j=\sqrt{1-\beta_j q^2/r^2},\ W_j=1/(r^2 c_j^3)\). Differentiation with \(m=-r\delta F/2\) gives
\[
 \frac{\delta\Phi_j}{\sqrt{\beta_j}}=
 \int_l^d W_j[(C(u)-\beta_j/r^3)T+h-\beta_j\mu/r^3]\,dr .
\]
Choose
\[
 K=\frac{\int W_2(2+\beta_2/r^3)}{\int W_1(2+\beta_1/r^3)},\quad
 A=KW_1-W_2,\quad B=W_2(g+\beta_2/r^3)-KW_1(g+\beta_1/r^3).
\]
Both A and B are strictly positive. Indeed \(W_2/W_1\) and its product with \((g+\beta_2/r^3)/(g+\beta_1/r^3)\) decrease. The first ratio at l is below K and the product at d is above K. The [interval checks](two_launch.py) give \(1.2902\ldots<K<1.4092\) on the first and \(1.0959\ldots<K<1.2357\) on the second, with the unrounded endpoints in the check. The respective primitives of \(W_j,\ W_j\beta_j/r^3\) are
\(-1/[(1+\beta_j)r c_j]\) and \(-[(1+\beta_j)/c_j+c_j]/\beta_j\).

By construction \(\int B=(2-g)\int A\). With \(Z=(C(u)+2)\int A\),
\[
 Z(P-T)=\int_l^d(A X+B\mu)\,dr .
\]
Divide the right by \(\int A\). It is at most \(h(w)+2\mu(w)\) on the inner band and at least this same number on the outer band. The two proposed inequalities force equality throughout. Positive weights and continuity force both functions constant on both bands. At u the common value \(h+2\mu=(C(u)+2)\mu(u)=0\) fixes both to zero.

## Separate the law of distance from the strength

The ratios K and gains Z use only the blank and the launch directions. They contain no energy or coupling. The proof works with **any** common value S substituted for T in the residuals. In particular, taking \(S=P_{uw}\) in the ordering argument gives \(P_{uw}\le P_{wv}\). Equality forces \(m=D=S\) everywhere on the band. A positive equality thus proves the inward inverse-square dependence on this domain, even before η is known. Both values zero are compatible with no extra attraction.

The strength check is separate. For example \(m=D=S\) with \(S\ne E/(4\eta)\) passes both sign tests and both bands agree. It fails the entropy prediction. Choosing η after the landings would hide that failure. The [independent gain test](shell_scale.md) and a common source, range and clock calibration are needed before claiming an unfitted Newton constant. The [three-rim proof](ThreeRims.lean) and [two-launch proof](TwoLaunch.lean) take their derivative and monotonicity premises as inputs. Neither calculates the physical landings.

## Resolution and a control

With exact calibration, error ε per band azimuth slope costs at most \(14\epsilon,77\epsilon\) respectively in P. If each cumulative landing slope has error ε, double the outer allowance. Include differencing, nonlinear and calibration errors separately. The proof is exact. Small errors can bound weighted deviations while leaving narrow endpoint gradients unresolved.

For a finite test the [calculation](two_launch.py) exposes `compare(middle, outer, error)`. Pass the two cumulative landing derivatives at each receiving rim, in order of launch sines 1/3 and 1/2. Under the signs and with exact radius and launch calibrations the following inequality remains useful when exact equality is unresolved. Put \(n=\delta\log N\) with \(n(u)=0\). The same comparison at Middle gives
\[
 P_{uw}\le \frac{n(w)+(C(w)+2)m(w)}{C(u)+2}\le P_{wv}.
\]
The routine lowers the first estimate by \(14\epsilon\) and raises the second by \(154\epsilon\) for error ε per cumulative derivative. An inverted interval rejects at least one premise or error allowance. The interval concerns this combination, which need not equal the pointwise pull. No source value enters the routine.

A second launch can matter even with the two ceilings. Set \(T=1,\ x=\max(8(w-r),0)\), \(\mu=-x^4,\ h=-C(u)(p x^4+(1-p)x^{64})\). Both increase weakly and both match zero at Middle and Outer. Choose p by setting the inner residual of launch 2 to zero, giving .125529 approximately. Both launch-2 landings and all rim clock ratios then pass, but launch 1 gives .49781405 instead of .51441155 at Middle. The inferred P values are .853064 and 1. This is a designed metric control.

**Held predictions.** At fixed launch the log incidence sine and the log interval ratio for two repeated tags on a stationary route must both change by \(64T/55\) at Middle and \(8T/5\) at Outer. Each observer takes the interval on its own clock. Repeat a radial route at fixed endpoints to avoid changing clock pairs across arms. Stable clock gains cancel in the log change. Origins and constant flight delays cancel within each pair. This does not recover the absolute one-way time from separate clocks.
