# A deadline test on 8’s sky

**2b · OW-27 · Level 202, opening 1486.** Observer 8 receives payments 3 and 198 from 19 at its own readings r and s. On all 992 archived settings the [signed records](../../../../openRSI/clock/returns/DEADLINES.md) put each reply back at 19 before the next triple. Consider the same free motion and equal periods hypothesis as in that test. Then the [intercept T inferred from three later directions](README.md) to a separate free beacon must satisfy

$$
 \boxed{\frac{T-r}{s-r}\ge
 1+\frac{1}{(1+149z)e^{47z}-1}
 =6.30749678\ldots}
$$

Here z is the positive solution of $e^{46z}+e^{-47z}=2+z$. Neither clock synchronization nor a conversion of 8’s unit to 19’s is required. A value of $6.3$ would already exclude the joint account if all allowed sky fits and timing errors stayed below the bound. T is an extrapolation in 8’s own units.

## What enters the comparison

* Keep 19 supported with equal proper period P, and 8 free from initial rest throughout the payments. In the same plane require nonnegative exposure, a linear tail of slope $b>0$ by issue 152 through issue 199 and coverage through the sky observations. The light paths and any waits must be causal in this account.
* Label the phase of each event by t, the reading of 19 in periods at the corresponding u, so $t=i$ at issue i. This is a correspondence in the proposed geometry. On 8’s path $d\tau_8=P e^{-q(t)}dt$ with $q=\log F$. From the deadlines the phase of r lies in $[3,4]$ and that of s in $[198,199]$.
* For any such phase brackets, the [positive pulse proof](PULSE.md) gives $Y(\tau_8)\le b(T-\tau_8)$ by concavity and the final tangent. Integrating gives $\log[(T-r)/(T-s)]\le b\Delta\tau_{19}$ for the corresponding phase span on 19. This weaker comparison also works with unequal periods.

The archived readings establish the two orders. The proper periods, free motion, exposure and sky calibration remain physical premises. The alternative with both observers supported still fits the orders.

## Sharp bound for these two deadlines

Put $x=bP$. We have $q\ge0$ and $0\le dq/dt\le x$, with equality in the upper bound on $[152,199]$. The two causal intervals give

$$
 \int_4^{198} e^{q(t)}\,dt\le\int_3^{199} e^{-q(t)}\,dt .
$$

Indeed in the plane the v increment on free 8 equals $s-r$, and must cover at least $u_{198}-u_4$. The right side bounds $(s-r)/P$ from above. The smallest allowed q at fixed x is $x(t-152)_+$. Substitution gives $e^{46x}+e^{-47x}\le2+x$. Strict convexity and negative initial derivative of the difference give $x\le z$.

Now **$q(199)\le47z$**. Otherwise the slope bound forces q above $z(t-152)_+$ throughout the final 47 periods and at least as high earlier. This violates the integral comparison, already saturated at that profile. Thus $q(199)-q(t)\le z\min(47,199-t)$. Write $t_s$ for the phase of s. Since $T-s=e^{-q(t_s)}/b$,

$$
 \frac{s-r}{T-s}\le x\int_3^{199}e^{q(199)-q(t)}dt
 \le 149ze^{47z}+e^{47z}-1.
$$

Taking the reciprocal and adding one proves the prediction.

**Scope of sharpness.** With closed deadlines take an impulse at 152 with $x=z$. Place 8 on the longitudinal axis with $v_8(u_3)=u_4$. The saturated integral gives $v_8(u_{199})=u_{198}$. The two visits at phases 3 and 199 admit null signals out and back with immediate replies. For strict deadlines use a slightly smaller strength. The positive slack lets the initial offset and the two visits move into the interiors. A smooth pulse concentrated just before 152 preserves strict slack by continuity. This establishes a limiting bound for the two orders alone. Other measurements can narrow it.

Run `python3 -IBS focus.py`. The [replay](focus.py) rechecks all 992 settings, brackets the limit between 6.30749678 and 6.30749679 with rational exponential bounds, and checks axial examples at $x=1/1081$ and $1/1080$ on opposite sides. The examples test the implication. The books contain no such measured slopes.
