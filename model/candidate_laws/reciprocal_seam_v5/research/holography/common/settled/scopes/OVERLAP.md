# Three round surveys determine the static de Sitter metric

[Question and correction](OVERLAP_PLAN.md) · [Detector implementation](VIEWS.md) · [Intrinsic chords](CHORD.md) · [Independent count draws](overlap.py) · [Receipt](overlap.json) · [Tests](test_overlap.py) · [Scope of the Einstein implication](README.md)

**2b · Exact implication.** Suppose three record surveys in a common stationary spherical geometry give the projected directions and logarithmic clock offsets below. If their independently measured round lengths agree with the metric on the corresponding tilted surfaces, the radial shift vanishes and the metric at three shared radii has the static de Sitter values. Round agreement on an open doubly covered interval then forces constant positive curvature there. The proof leaves the lapse and radial ruler unknown. It needs no Einstein equation, stress tensor or gravity measurement.

**2a · Evidence.** On the prepared Level 202 detector the same signed exchange line used for the area response supplies a working shutter calibration. The three inferred curvature scales agree within the counting errors. A rival choice with identical angular distributions fails all three overlap comparisons. What remains physical is the identification of the different launches as surveys of common events, with exchange lengths and first-arrival offsets measuring the same proper metric. The experiment programs how a clock uses observed records. It does not determine the rate of an independently moving body.

## The readings

Use the [same v5 registration](README.md#registration). Keep $q=1/2$ and the scale $a=L\sqrt q$ fixed. The different $q$ settings of [the source experiment](HELD.md) would not provide three views at one scale. For a reference visibility $R_i>0$ write $x_i=R_i^2$. Let $n$ be a unit bearing on the observer's sky. A calibrated aperture gives $w$, $\gamma^2=1+|w|^2$ and $M=I+ww^t/(1+\gamma)$. Thus $M^2=I+ww^t$. The two parts of the survey give
$$
 u=R_i M n,\qquad T=\operatorname{atanh}(s_i b)+T_{0i},
 \qquad b=w\cdot n .
$$
Here $u$ consists of measured sign means. The time offset comes from the difference of two mean counts of record highs on first arrival. Only the ratio of shutter probabilities enters and $s_i>0$ is measured separately on each rim. Each offset origin is arbitrary. Interior readings have $|s_i b|<1$. Taking the same units for differences between paired clock offsets is a calibration. The chart need not be orthogonal.

A second apparatus on matched **original** launches compares signed odd-line frequencies under a common filter. After division by its measured gain and AC incidence write the frequency as $P(u,v)=1-u\cdot v$. Thus
$$
 2P(R_i n,R_i m)-P(R_i n,R_i n)-P(R_i m,R_i m)
 =x_i|n-m|^2 .
$$
Taking infinitesimal differences gives the round tangent $x_i|dn|^2$ in units $a^2$. This is a separate measuring rule for lengths. Applying it directly to projected means instead gives an ellipsoid. Equating the intrinsic length and the length of the corresponding spacetime displacement is the testable **matching premise**.

## Proof

Use the general stationary, spherically symmetric quadratic form in the measured coordinates on a region with timelike stationary clocks,
$$
 ds^2/a^2=A(y)|du|^2+B(y)(u\cdot du)^2+
  2H(y)(u\cdot du)dT-f(y)dT^2,\quad y=|u|^2,\quad f>0.
$$
Assume the same four coefficients at matched readings of the same $y$. In the proof a shared sample means both antipodal directions and two independent tangent directions at each of the three surveys. Choose three distinct $y_j$ in the common interior $x_i<y_j<\gamma^2x_i$ with finite clock offsets. Then
$$
 y=x_i(1+b^2),\quad |du|^2=x_i(|dn|^2+db^2),\quad
 u\cdot du=x_i b\,db,\quad dT=\frac{s_i\,db}{1-s_i^2 b^2}.
$$
First use a nonzero tangent with $db=0$. This forces $A=1$. Next compare $(n,dn)$ with $(-n,-dn)$ for $db\ne0$. Only the shift term reverses. Since $b\ne0$, $H=0$. Finally the remaining tangent equation reads
$$
 \frac{1+B(y)(y-x_i)}{f(y)}
 =\frac{d_i}{(t_i-y)^2},\qquad d_i=x_i/s_i^2>0,\quad t_i=x_i+d_i>y .
 \tag{1}
$$
In an already calibrated areal chart $A=1$ one may equivalently compare area elements and use their antipodal differences. The azimuthal tangent already has the right length and is orthogonal to the other principal tangent.

**A three-point argument.** Order $x_1<x_2<x_3$ and choose $\lambda=(x_3-x_2)/(x_3-x_1)$. The left side of (1) is affine in $x_i$. Hence at each of the three $z=1/(t_2-y_j)$,
$$
 \frac{\lambda d_1}{[1+(t_1-t_2)z]^2}
 +\frac{(1-\lambda)d_3}{[1+(t_3-t_2)z]^2}=d_2 .
$$
All denominators before squaring are positive throughout that interval. Unless $t_1=t_2=t_3$, at least one positive summand is strictly convex and the other is convex. A strictly convex function cannot equal the same constant at two endpoints and an interior point. Thus all three $t_i$ equal one $C$. This argument uses three distinct depths and no derivatives of the observed coefficients.

With this constant, (1) becomes $(C-x_i)/(C-y)^2$. At any depth where the equation holds for two distinct rims the slope and value at $x=y$ fix
$$
 f(y)=C-y,\qquad B(y)=1/(C-y).
$$
The same constant propagates to other triples through shared calibrations. On an **open** region of such agreement put $\rho=\sqrt{y/C}$. Then
$$
 ds^2=a^2 C\left[-(1-\rho^2)dT^2+
     \frac{d\rho^2}{1-\rho^2}+\rho^2d\Omega^2\right].
$$
Equivalently $(\sqrt{C-y}\sinh T,u,\sqrt{C-y}\cosh T)$ lies on the de Sitter hyperboloid in survey units. A common offset may be set to zero. Each central slice has $X^0=R_i b$, $X^4=\sqrt{C-x_i}$ after its own origin shift. The curvature radius is $a\sqrt C$. In signature $(-+++)$ the Einstein tensor there is $-3g/(a^2 C)$. Three isolated depths only give **values** of the metric. They have no derivative or curvature content by themselves.

## How the clock can select $C=1$

On independent inputs of equal radius measure the two-neutral odd frequency with a parallel pilot $P_+$, reversed pilot $P_-$ and fair pilot $P_0$. Do this before the spatial projection. All three include losses and the same gain. The ordered [generator check](../skysource/BOOSTED.md) gives them in the ratio $1-x:1+x:1$. Use the difference $D=(P_--P_+)/2$ and set the clock contrast by the ratio $s^2=D/P_+$. The controller uses only these counts, including both odd orderings. The stronger pair shutter is degraded to the measured contrast by random reversal. The angular controller does not read this ratio. In the ideal comparison $d=1-x$, $t=1$. Thus the finite instructions for comparing counts meet (1) for every tested radius without using the lapse or an Einstein residual in the inversion.

**Why the parallel reference?** Within the class $s^2=D/(\alpha P_++\beta P_0+\delta P_-)$, with fixed nonnegative coefficients summing to one, $t=1+(\beta+2\delta)x$. A common pole at different radii forces $\beta=\delta=0$. This selection uses round metric agreement as an independent requirement. It does not force the entire class of admissible clocks. A fixed extra scale multiplying all the $s^2$ changes the calibration and requires a separate test.

**Control.** Use $s^2=D/P_0=x$ instead. At its own equator each sphere would infer unit lapse. Yet $d=1$, $t=1+x$ gives $(1+x-y)^{-2}$ in (1), strictly convex in $x$. No choice of radial coefficient and lapse at a shared depth makes those three values affine. The two shutters preserve the same projected means, clock rule and launch distributions. Only the reference changes.

## Finite evidence

At the same XY setting $w=(4/7,4/7,0)$ use $R_i=47/64,48/64,49/64$. On the actual contacts the two first-arrival contrasts in the [experiment](overlap.py) use a **fresh** measured pilot triple per rim. The fit sees only the Z equator signs and four X,Y clock comparisons. It takes $x$ from the square of the half-difference of the Z means. It estimates $s$ by the signed average of the four hyperbolic tangents of half the opposite mean count differences divided by $4/7$, using the exact native filter calibration. A separate [chord comparison](CHORD.md) tests the intrinsic metric. The probes of three depths are **inferred from the linear angular and shutter laws** verified on the transfer operators. They are not nine independently observed physical points.

| $R$ setting | Exchange reference $t$ | Simultaneous interval | Fair reference $t$ |
|---|---:|---:|---:|
| 47/64 | 1.000004 | [0.999793, 1.000215] | 1.539325 |
| 48/64 | 0.999995 | [0.999799, 1.000192] | 1.562488 |
| 49/64 | 0.999986 | [0.999803, 1.000168] | 1.586177 |

Subtract the middle ordinate in (1) from the interpolation of the outer two. Zero is required in every column. The intervals below are rounded outwards.

| $y$ | Exchange reference | Fair reference |
|---|---:|---:|
| 5/8 | [−.00516, .00514] | [.00032, .00390] |
| 3/4 | [−.01896, .01889] | [.00076, .00673] |
| 7/8 | [−.16421, .16365] | [.00199, .01264] |

The large last interval illustrates poor conditioning near a pole. Passing this comparison cannot establish exact equality. The direct intervals on $t_i$ use the extra measured angles and timing contrasts. [Stability](STABILITY.md) treats the different question of what small interpolation residuals alone imply.

**Errors.** Each setting uses $N=2^{36}$ completed signs per axis or clock arrivals per direction and at least $2^{34}$ expected gain-weighted primary opportunities for each pilot. All are aggregate simulations. Condition on the actual calibration counts. Hoeffding gives each sign mean error at most $\sqrt{48/N}$ except with probability $2e^{-24}$. For first-arrival counts each rate is at most 12. With $\epsilon=.000093$ the two-sided Poisson bound per mean is $2\exp[-N\epsilon^2/(2(12+\epsilon))]$. The half-difference and $\tanh$ do not increase the common bound. The joint failure probability over 54 sign means and 72 clock rates including the [truncation bound](VIEWS.md) is below $10^{-8}$. [Interval propagation](test_overlap.py) uses the monotonic decrease of $d/(x+d-y)^2$ in both $x,d$ on $x<y<x+d$. The tests check all interval vertices. The intervals assess the realized detector settings. They give no error bound for the identification of the detector events with the same physical region.
