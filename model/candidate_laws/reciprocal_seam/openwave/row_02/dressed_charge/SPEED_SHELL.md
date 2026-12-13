# Can gains and speeds weigh the moving charge without a momentum calibration?

On fresh copies, observers 5017 and 5019 can infer a **low-speed guide inertia of 0.04087 to 0.04245** from the charged lower alone. Halving the exchange strength gives **0.15793 to 0.17600**. These intervals use the neutral hand and count displacement in guide pitches. The same two readings predict a third speed at each strength.

In the [two-speed comparison](VELOCITY.md) the stronger push slows the charge. Here all three measured speeds rise with kinetic energy. Even so, they exclude every positive free relativistic mass with one limiting speed on this clock and ruler. This comparison leaves the limiting speed free and needs no assignment of momentum to a kick.

[Calculation](speed_shell.py) · [Independent carrier and interval checks](test_speed_shell.py) · [Launch and counter](RECOIL_CLOCK.md) · [Velocity reading](MOVING_CLOCK.md)

## Two readings at each launch

Use the [strict service at 2661 and 2663](NATIVE_ARM.md) on Level 4 of `20261203-electric-seams-v1`, seed 2026120113. The run manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal supplies the enrollment and a sharp outcome. Use both collars and bring the negative lower to 2661 on either assignment. The companion stays at 2682. This is a replica on the 66-position vacancy guide. The shutters, field preparation, tilt, calibrated launch, phase compensation, coherent controls, simultaneous contact release and equal local record counts are supplied.

For each of 1, 2 and 4 tilted holds use the [phase and bank detector](recoil_clock.py) with the lower moving. Observer 5017 counts committed release records. The neutral exchange calibration gives one exposure per three records. Measure the gain $K$ against the zero-kick line by comparing both quadratures at 5017 and 5019 after nine records. On separate copies, observers report whether the lower lies to the right of cut 32 at zero or twelve records. The change in probability times $66/4$ measures the carrier speed $v$ in pitches per exposure. This comparison requires a uniform pitch and interprets the cut current at the prepared density as the velocity. No physical length is assigned to a pitch.

The settings probe rising speeds where a simple ordering test is inconclusive. The guide spectrum and the target were known when choosing the tests. The fourth hold supplies a separate speed check with the parameters fitted only at one and two holds. The changed release halves the charged exchange gain on both matchings and retains the alphabet, routing, charge writes, support fields and neutral clock.

| Gain setting | Holds | Simulated $K$ | Simulated $v$ |
|---|---:|---:|---:|
| 1 | 1 | 0.0277542 | 0.798662 |
| 1 | 2 | 0.0767850 | 0.930330 |
| 1 | 4 | 0.1826352 | 0.958396 |
| 1/2 | 1 | 0.0084019 | 0.276794 |
| 1/2 | 2 | 0.0276863 | 0.397260 |
| 1/2 | 4 | 0.0761470 | 0.456197 |

## Recovering the inertia

For the positive branch of the [two-site interior](CURRENT.md), let $M>0$ be the half-gap and $J>0$ the exchange strength. With phase displacement $q$, the excess over the zero-speed line is $K=\sqrt{M^2+J^2\sin^2q}-M$. The cut current gives $v=J^2\sin q\cos q/(K+M)$. Write

$$
d_m(k)=k(2m+k),\qquad g_m(k)=\frac{d_m(k)}{(m+k)^2}.
$$

Eliminating $q$ gives $v^2=g_M(K)[J^2-d_M(K)]$. The two measured pairs must therefore give the same $J^2=v^2/g_M(K)+d_M(K)$. Solve for $M$ by equating those expressions. Neither kick angle, measured electric price nor gain setting enters this inverse. The coefficient $I=\lim_{K\downarrow0}2K/v^2=M/J^2$ is the inertia in energy units per squared speed. This limit uses the period-two continuation of the measured interior. The finite device tests three launches.

| Setting | Fitted $M$ | Fitted $J$ | Forecast $v$ from four-hold $K$ |
|---|---|---|---|
| 1 | 0.04105 to 0.04226 | 0.99778 to 1.00220 | 0.95569 to 0.96118 |
| 1/2 | 0.04030 to 0.04318 | 0.49528 to 0.50516 | 0.44992 to 0.46273 |

A measured four-hold speed interval disjoint from the forecast would reject this model. Both forecasts pass. The independent electric price $(238-235)/72=1/24$ lies in both half-gap intervals. The change of inertia isolates the contribution of the exchange dynamics.

## A free shell gives incompatible readings

For a single free body let $R$ be its positive rest energy. The [mass shell](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) gives $(R+K)^2=R^2+c^2p^2$. If the measured velocity is its mechanical velocity $c^2p/(R+K)$ along this guide, then $v^2=c^2g_R(K)$. The same equations for the inverse apply with the term $d_M(K)$ omitted from the squared speed coefficient. Each pair can choose its own limiting speed for the test. A common shell would have to place the same $R$ in both intervals.

| Setting | $R$ from one and two holds | $R$ from two and four holds |
|---|---|---|
| 1 | 0.03964 to 0.04081 | 0.02792 to 0.03025 |
| 1/2 | 0.03911 to 0.04187 | 0.03498 to 0.03717 |

The [tests](test_speed_shell.py) check the separation independently at $R=0.038$. For $b>a>0$, $g_R(b)/g_R(a)$ increases with $R$ since $\partial_R\log g_R(k)=-2R/[(k+R)(k+2R)]$. The first ratio of squared speeds exceeds its largest possible prediction at that $R$. The second lies below its smallest. In a detector control, three inputs from a shell with $R=0.04$ admit that common value and reject the guide forecast.

There is an exact obstruction even for arbitrarily small, distinct positive gains in the interior law. Put $x=M+K$, $B=M^2(J^2+M^2)$ and $F(K)=J^2+2M^2-x^2-B/x^2$. This is the squared speed derived above. Suppose $F=c^2g_R$ at three such gains. Both also vanish at zero. By Rolle's theorem $F'/g_R'=c^2$ at three distinct points because $g_R'>0$. Its derivative must vanish twice. Since $F''=-2-6B/x^4<0$, each of those two points would obey

$$
R=-3F'/F''-K=M-\frac{4x^5}{x^4+3B}.
$$

The right side decreases strictly for $x>0$. Thus the exact interior law fails the common shell on any three distinct positive gains. The finite detector need not resolve an arbitrarily small difference.

## Resolution and inversion

The counter draws sixteen batches of $2^{34}$ accepted inputs for each of 36 binary settings with seed 266124. The replay lists positive and rejected counts for each panel in the order odd fraction, local quadrature, two phase readings and two right-bank fractions. The [conditional sampling rule](recoil_clock.py) also draws every rejection total. These are precision simulations. Hoeffding's inequality and a union bound give simultaneous frequency radius $r=0.000005$ with failure probability below 0.00008, including trials conditional on calibration.

The [finite-path estimate](MOVING_CLOCK.md#finite-aperture-and-counts) allows $10^{-10}$ in the central comparisons. With $t=J\sin q$, $E=\sqrt{M^2+t^2}$ and $q=n/18$ at the tested $n$, the calibration vector has norm $(t/E)\sin^2(3E)>0.012$. The launch angle error is below $a=\tfrac12\arcsin[\sqrt2(r+10^{-10})/0.012]<0.000295$. The speed error is at most $2a+33r+10^{-10}<0.0008$. The unwanted line has weight at most $a^2$, so the return amplitude changes by at most $2a^2$ and visibility exceeds 0.999. The gain error is below $[\arcsin(2a^2+10^{-10})+\arcsin(2\sqrt2r/0.999)]/3<0.000006$. All six kinetic phases lie inside the principal branch. The intervals cover simulated counting and the stated aperture bound with the supplied calibration.

For either inverse, bound $v^2/g_m(k)$ above by using the upper speed and lower gain, and below by the reverse endpoints. Bound the added $d_m(k)$ separately by monotonicity. Subtract opposite bounds of the two settings. Each difference has the form

$$
A+Dm+m^2\left[\frac{u^2}{a(a+2m)}-\frac{v^2}{b(b+2m)}\right].
$$

Here $a,b$ are gain endpoints in the denominators and $u,v$ the corresponding speed endpoints. The ordered intervals give $A<0$, $D\le0$. The code requires $u^2/a-v^2/b+2D>0$. Multiplying by $(a+2m)(b+2m)$ gives negative constant and linear coefficients and a positive cubic coefficient. There is exactly one positive root by Descartes' rule and continuity. Rational bisection on both differences encloses all feasible positive scales. Propagate the endpoints through the second reading, the low-speed limit and the speed prediction by monotonicity. The displayed intervals round outwards.

This test weighs a guided response. It excludes the stated free interpretation even if observers reassign each kick's momentum. It leaves the energy offset per conserved stock, the identification of an electron and its vacuum rest energy undetermined. No OpenWave credit is requested.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.speed_shell"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_speed_shell.py
~~~
