# A joint test of a release and a ray

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Switch all 1,040 purchases from donor 10 to donor 3. If the [clock proposal](README.md) describes these observers in one static spherical vacuum band per setting, one of the two observers must see changes in **both** the initial acceleration of a released probe and the turning of an oblique ray. Their changes must have the same sign. The released probe can even start outward on both trials. This is a conditional prediction, with a [competing equal-rate account](FRONTS.md#what-remains-possible) of all the measured endpoint orders.

[Prediction before acquisition](FRONT_PLAN.md) · [Measured inputs](FRONTS.md) · [Numerical bounds](fronts.py) · [Source control](GRANT.md)

## What must be true of the records

* At both settings use stationary observers 19 and 40 at fixed areal radii. Use light-speed units. The [spherical comparison](../../../experiments/tidal_shape/WEAK.md) has $F^2=1-2M/r-\lambda r^2>0$ across the intervening band, with $M\ge0$ constant within each exposure and the same $\lambda$ across exposures. It assigns proper durations $\tau_i=F_iD$ to the exposure. D is a comparison parameter. Each clock belongs to an observer.
* Require the recorded causal links to map to causal paths crossing the intervening band without shortcuts. Allow arbitrary nonnegative waits. Use the same duration comparison for the period that contains the links. A long-run mean alone needs the link count in that same long-run limit.
* Require each station's duration for a complete exposure to be its fixed gain times the square root of the receipt count. For the two extremes this gives a factor $C=216/96=9/4$ between the two values of $F_{19}/F_{40}$. The proof below can instead start with this rate contrast measured independently. Two identical radii cannot yield it.
* The probe is released freely from rest. Light travels on a direct null geodesic and the local radial frames are registered in the same sense. No such probes or clocks are identified by the payment records alone.

## Bound registered in advance

A radial ray takes optical interval $J=|\int dr/F^2|$ between the two stations. A causal traversal takes at least J by the static line element. The records give 64 alternating links within a single observer's exposure at each extreme. Thus $D\ge64J$ even with waits.

Write $g=M/r^2-\lambda r$ for the inward initial areal acceleration. The inward initial acceleration of local proper range is $A=g/F$ because the release speed vanishes and radial proper length has derivative $1/F$. It also equals the radial derivative of F. Along the band $d\log F=g\,dr/F^2$. The maximum of $|g|$ is at an endpoint, by monotonicity for nonnegative $\lambda$ and positive convexity otherwise. Therefore
$$
\max_i |A_i|\tau_i\ \ge\ 64\,|\log(F_{19}/F_{40})|.
$$
At one of the two settings the right side is at least $32\log(9/4)>25.94$. This is initial acceleration times a duration, and says nothing about the speed reached during the exposure. The argument needs no choice of a pilot, radius ratio or angular separation.

## Stronger prediction developed after the count test

Use an outward radial reference and an oblique ray with local angle $\theta$ in its plane. Measure angular change per unit path length $\ell$ in stationary local frames. Define
$$
P=\frac{1}{\sin\theta}\frac{d\theta}{d\ell}=A-F/r .
$$
Indeed [conservation along the ray](../../../experiments/tidal_shape/ONE_RAY.md) fixes $r\sin\theta/F$, and $dr/d\ell=F\cos\theta$. Work away from a turn. Adding the coordinate azimuth $\phi$ to $\theta$ adds $1/r$ to P since $d\phi/d\ell=\sin\theta/r$. That term cancels between preparations. This convention uses radial frames, distinct from spatial parallel transport. This compares a local change in direction. A total deflection requires the angular sweep along the ray.

Label the larger geometric mass by H, the smaller by L. Select t as the station where F drops by the larger factor from L to H. If X=1040 has larger mass, t is 40, otherwise 19. The same t obeys
$$
\boxed{\tau_{t,H}|\Delta A_t|>32.43,\qquad
\tau_{t,H}|\Delta P_t|>17.29,\qquad
\Delta A_t\,\Delta P_t>0.}
$$
Here each difference is H minus L. A gain common across the two readings at that station cancels in the products with time. The mass ordering itself requires a measurement. If it is unknown, test both assignments.

### Proof

Use $r_t$ as length unit, so $r_t=1$. Write $x=\lambda r_t^2$, $h=1-3x$, $e=F_{t,H}^2$ and $u=F_{t,H}/F_{t,L}$. At the other station s the corresponding ratio is $Cu<1$. Define
$$
W(r)=r-xr^3-2M_H,\qquad
W(1)=e,\quad W(r_s)=Ke,\qquad
K=\frac{C^2(1-u^2)}{1-C^2u^2}>1 .
$$
The last equality follows because $r(F_L^2-F_H^2)=2(M_H-M_L)$ at both stations. Also $e/u^2\le1-x$. With $n=1,3$ set $B_n=(h-nF_t^2)/(2F_t)$, respectively A and P. Direct subtraction gives
$$
\tau_{t,H}\Delta B_n=\tfrac12 D_H(1-u)(h+n e/u).
$$

**Optical length.** Follow W from 1 until the first point with $W=Ke$ in the direction of s. With optical coordinate $d\rho=dr/F_H^2$ one has $d\log W/d\rho=1/r-3xr$. If $x\ge0$, W is concave and the absolute derivative of its log in this coordinate is at most $|h|$ on this first segment. In particular $h=0$ could never reach the larger value. For $x<0$ the radius increases, and at $W=ve$ convexity gives $r\le1+(v-1)e/h\le1+u^2(v-1)$. The derivative is at most $hr$. Thus in either case
$$
|h|J_H\ge\int_1^K\frac{dv}{v[1+u^2(v-1)]}=\frac{2\log C}{1-u^2}.
$$

**Possible cancellation.** For $h>0$ both changes are positive. For $h<0$ write $v=\sqrt{3x}>1$. The maximum of W at $1/v$ gives
$$
(K-1)e\le\frac{(v-1)^2(v+2)}{3v}.
$$
Consequently $w=e/(u|h|)$ satisfies
$$
(K-1)w^2\le\frac{(3-v^2)(v+2)}{9v(v+1)^2}\le\frac16,
\qquad u^2+6w^2\le\frac1{C^2-1}.
$$
Whenever $\gamma^2+n^2/6<(1-\gamma)^2(C^2-1)$, Cauchy gives $\gamma u+nw<1-\gamma$. The change has the sign of h and $|h+n e/u|>\gamma(1+u)|h|$. The same estimate holds directly for positive h with the choices below since $u<1/C$. Combining the two bounds gives
$$
\tau_{t,H}|\Delta B_n| > (D_H/J_H)\,\gamma\log C .
$$
For $C=9/4$ use $D_H/J_H\ge64$ and $\gamma=5/8,1/3$ for $n=1,3$. The [reader](fronts.py) checks the constants with rational lower sums for the logarithms.

**A stronger release test for clocks using only local prefixes.** For 312 and 728 on command zero, take the [30 nested intervals](FRONTS.md#which-clocks-fail). Normalize each duration by that station's larger full exposure duration. Every enclosure costs at least twice $J/D$ of its outer trial plus $\sqrt{15/11}$ times the inner normalized duration. Each trial supplies 15 enclosures. Thus for either trial $D/J\ge2\sum_{k=0}^{14}(15/11)^k>571$. With $C=15/11$, $n=1$ and $\gamma=3/8$ the change in release acceleration times the larger-mass duration exceeds **66.4**. The argument uses transferable local elapsed times on the identical prefixes through receipt 93. A retrospective clock assigned after other histories arrive need not pass this test.

## Controls and limits

* **Changing the length scale.** In the [two earlier examples](README.md#two-accounts-of-the-same-clocks) denote the units multiplying radii and masses by L and the unit multiplying D by T. At X=0 put $m=1/(1+c)$ and use the dimensionless radii from those examples. Then $J/L=r_{19}-r_{40}+2m\log[(r_{19}-2m)/(r_{40}-2m)]$. The new data require $L/T<0.0038$ for $c=2$ and $<0.0162$ for $c=3$. Setting these two scales equal fails. Smaller scales can preserve both angle predictions since every strict order on the finite domain has some positive slack.
* **Both probes can start outward.** Set $\lambda=1$, $D^2=D_0^2(1+0.6z)$ and $M=0.02+0.001z/(1+0.6z)$. For each [normalized slope](README.md#a-test-of-the-clocks) a choose the root of $r-r^3=0.04+0.002/(0.6-a)$ between 0.97 and 1. Then $D^2F^2$ is proportional to $1+az$ with a fixed positive gain. The band remains static and $g<0$ throughout for $-1\le z\le1$. Increasing the common duration scale permits all finite causal transfers. In contrast the zero-$\lambda$ examples have positive g everywhere.
* **What this leaves open.** Matched causal marks give a time budget once calibrated. The data do not establish those physical durations, the vacuum relation, a free ray, an independently weighed source, or its coupling to the areal response. In particular inferring M from the same acceleration would not test the strength of gravity. Both rows remain conditional.
