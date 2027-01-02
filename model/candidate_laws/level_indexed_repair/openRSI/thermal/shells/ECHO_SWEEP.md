# Where did the ray hit the ring?

**2b · OW-27 · conditional finite prediction.** A measures return times on its own clock. B keeps the impact mark on a surveyed ring hidden. A can bound the angle from the starting meridian to B's mark using finitely many echoes. In one curved synthetic example ten timings give **0.50096538 to 0.50096552 radians** before instrument error. The direct angular integral gives 0.5009653852. This comparison needs neither optical sign in [the two-band test](LIGHT_BANDS.md).

[Replay the synthetic checks](echo_sweep.py). The level-indexed repair records still need a physical ray, clock and ring calibration. This test supplies a static spherical description of the observations. It makes no claim that the law has generated that description.

## What A and B would compare

A launches from surveyed areal radius $R$ to a stationary ring at a fixed larger radius. Let $p$ be the sine of the local angle from the outward radial direction. A records $t(p)$, half the elapsed time to a return that retraces the outgoing path, after removing the turnaround delay in A's units. Use local light speed one. Require a common direct branch progressing outward through the same radial interval, with calibrated launch angles and a finite return. Follow one sense of rotation and register the unwrapped angle. No comparison of clock origins enters.

Choose a target $0<P\le p_{\max}\le1$. Check that a launch at $p_{\max}$ traverses the interval. One may use $p_{\max}=P$ with a wider bound. For the positive nodes $v_i$ and corresponding weights $w_i$ of the $2n$-point Gauss–Legendre rule on $[-1,1]$, measure the $n+2$ durations at $0,P,Pv_i$. The positive half of the rule has weights summing to one. Reserve **every impact angle**, including the one at $P$. The duration at $P$ is an input.

$$
g(z)=\frac{t(\sqrt z)-t(0)}{z},\qquad
L=\frac P R\left[g(P^2)+\sum_{i=1}^n w_i g(P^2v_i^2)\right].
$$

The sweep $\Phi(P)$ to the hidden mark satisfies

$$
0\le \Phi(P)-L\le
 \frac{P g(P^2)}{R(4n+1)}
 \left(\frac P{p_{\max}}\right)^{4n}.
$$

For $P=1/\sqrt2$, a successful grazing launch and $n=8$, the factor on $P g(P^2)/R$ is below $4.63\times10^{-7}$. The grazing launch supplies a reach check. Its duration is unused. If each half-duration has absolute error at most $e$, take each difference at its low or high end $\pm 2e$, keeping differences nonnegative. All coefficients in both endpoints are positive. Small launch angles amplify timing errors. Angle, radius and path uncertainties need separate control. For a preparation contrast subtract opposite ends of the two full intervals.

## Why the timings bound the angle

In the observers' static spherical description let $d\ell$ denote proper radial length and $N(r)/N(R)$ the relative stationary clock rate. The optical radial length in A's units and a dimensionless angular factor are

$$
dx=\frac{N(R)}{N(r)}d\ell,\qquad
y=\left[\frac{R N(r)}{r N(R)}\right]^2 .
$$

The optical line element in the ray plane has squared length $dx^2+(R^2/y)d\phi^2$. Its conserved angular momentum for unit optical speed is $Rp$. Thus

$$
t(p)=\int\frac{dx}{\sqrt{1-p^2y}},\qquad
\Phi(p)=\frac p R\int\frac{y\,dx}{\sqrt{1-p^2y}} .
$$

Successful passage at $p_{\max}$ gives $0<y\le p_{\max}^{-2}$ everywhere. Differentiation below the endpoint gives $t'(p)=Rp\Phi'(p)$. Integrate by parts after subtracting the radial time, using $t(p)-t(0)=O(p^2)$, to get

$$
\Phi(P)=\frac P R\left[g(P^2)+\int_0^1g(P^2v^2)\,dv\right].
$$

This also holds at integrable tangency by monotone convergence. At fixed $R$ the corresponding first variation uses $[t_1(\sqrt z)-t_1(0)]/z$. Dropping the radial change would leave a spurious singularity.

Expand $g(P^2v^2)=\sum_{j\ge0}a_jv^{2j}$ with

$$
a_j=\frac{\binom{2j+2}{j+1}}{4^{j+1}}P^{2j}\int y^{j+1}dx,
\qquad 0\le a_{j+1}\le (P/p_{\max})^2 a_j .
$$

The series sums to $g(P^2)$ at $v=1$, including any finite grazing return. By evenness the half rule integrates through $j=2n-1$ exactly. For later terms the Hermite polynomial matching value and derivative at all $2n$ nodes has degree at most $4n-1$. The interpolation remainder has the sign of the $4n$th derivative of $v^{2j}$ times a squared node product, hence is nonnegative. The rule integrates the polynomial exactly and underestimates each later monomial. Its total shortfall is bounded by

$$
\sum_{j\ge2n}\frac{a_j}{2j+1}
\le\frac{(P/p_{\max})^{4n}}{4n+1}\sum_{j\ge0}a_j .
$$

This proves the interval for full spherical profiles. A signed first variation or a rotation average of nonspherical perturbations need not have nonnegative coefficients. The linear integral identity transfers under the [registered first variations](MEAN_FIELD.md), but this finite error bound needs its own hypotheses.

## Controls and limits

Run `python3 -IBS echo_sweep.py`. With $s=r/R-1$ from zero to one, the checks use $1/y=1+as+bs^2$ and $dx/R=(1+cs+ds^2)ds$. The flat control $(a,b,c,d)=(2,1,0,0)$ also checks both exact Euclidean formulas. Two nonlinear controls use $(0.7,2.2,-0.7,1.3)$ and $(3.1,-1.1,0.8,-0.6)$. The example above uses the first nonlinear profile at $R=2.75$. Three rule sizes and four target angles, including tangency, give 36 checks against a separately integrated angle with numerical tolerance $10^{-10}$. The analytic bound concerns exact timings. The floating-point replay checks the formulas.

Opposite timing errors on radial and oblique echoes stay within the enlarged interval. An unreported extra 0.01 in the target half-duration excludes the correct mark in all three eight-node tests at $P=1/\sqrt2$. A hidden wait can defeat the interpretation. Conversely the [conformal control](LIGHT_BANDS.md#a-control-even-with-every-angle) preserves both timings and marks while changing an intermediate release. The result predicts one optical reading from others. Independent source strength and a prediction for free motion remain open.
