# Four survey planes at one registered direction

**2a · Access.** The [XY aperture](views.py) and two rotations of the signal rails suffice in closure. One receiver D can compare all four offsets by the same first-arrival rule. The rotations have a fixed positive limiting gain. This is a construction on the [Level 202 fork 204 apparatus](CHORD.md), with no additional trial bank.

**2b · Matching.** The four surveys can be centred at identical *reported* coordinates. To apply [the ten comparisons](Four.lean) to one physical metric requires that their centres and tangent units actually match. Setting the four clock origins by a shared readout does not prove physical simultaneity.

## Choosing the launches

Use $q=1/2$, $\gamma=9/7$ and $|w|=4\sqrt2/7$. Write the [survey laws](OVERLAP.md) as
$$
 u=RMn,\quad M=I+ww^t/(1+\gamma),\qquad
 T=\operatorname{atanh}(\sigma_R w\cdot n)+T_0.
$$
Here $\sigma_R$ is the measured shutter contrast per unit $w$. Let $u_*=\sqrt Y e_3$, $X=R^2$, $X<Y<\gamma^2 X$. Choose a unit transverse direction $e$ and sign $\epsilon$. Point the aperture and launch at
$$
 w=\sqrt{(\gamma^2X-Y)/Y}\ e+
       \epsilon\gamma\sqrt{(Y-X)/Y}\ e_3,
 \qquad n_*=M^{-1}u_*/R .
$$
Since $M^{-2}=I-ww^t/\gamma^2$, the launch has unit norm, $w\cdot n_*=\epsilon\sqrt{Y-X}/R$ and the projected centre is $u_*$. The sign reverses the longitudinal component of the aperture.

Use the coordinates of [Four.lean](Four.lean), $s=dT$, $z=u_*\cdot du$, $du=(x,y,z/\sqrt Y)$. Differentiating $u^t M^{-2}u=X$ with the aperture held fixed gives $w\cdot du=\epsilon\gamma z/\sqrt{Y-X}$. Put $t_R=X+X/\sigma_R^2>Y$. The plane is
$$
 e\cdot(x,y)=\epsilon k_R z,\qquad s=\epsilon a_R z,
 \quad k_R=\frac{\gamma X}{\sqrt{Y(Y-X)(\gamma^2 X-Y)}},
 \quad a_R=\frac{\sqrt{t_R-X}}{(t_R-Y)\sqrt{Y-X}} .
$$
Every vector on it pulls back to the bearing tangent $dn=M^{-1}du/R$. The independent [chord ruler](CHORD.md) measures $X|dn|^2$ there. The comparisons are homogeneous, so they can use unit tangents and rescale.

| Rim | $e$ | $\epsilon$ | Plane |
|---|---|---:|---|
| $R=47/64$ | $e_1$ | + | $s=az,\ x=kz$ |
| $R$ | $e_2$ | + | $s=az,\ y=kz$ |
| $R$ | $-(e_1+e_2)/\sqrt2$ | − | $s=-az,\ x+y=\sqrt2 k z$ |
| $R'=49/64$ | $e_1$ | + | $s=bz,\ x=mz$ |

Take $(a,k)=(a_R,k_R)$ and $(b,m)=(a_{R'},k_{R'})$. At the ideal exchange calibration $t_R=t_{R'}=1$, $a_R$ increases strictly with $X$. With the [measured XY intervals](overlap.json) the same comparison holds conditional on transferring those calibrations. At $Y=5/8,3/4,7/8$ the respective upper bounds on $a$ are 6.187, 5.919, 9.386 and lower bounds on $b$ are 8.700, 6.353, 9.564. Substitute interval endpoints since $a_R$ increases in $X$ and decreases in $t_R$. Thus $b-a>0.17$ and $a>0$. These are bounds on the supplied direction law, without a fit to metric coefficients.

## Rotating the same instrument

Choose the shorter rotation $O$ taking $w_0=(4/7,4/7,0)$ to $w$. Its axis is $w_0\times w$ and its angle has cosine $w_0\cdot w/|w|^2$. Apply $O^t$ to the bright launch before either XY experiment. On the angular copies rotate the result by $O$ before reading. This gives $OM_0O^t=M$ and $w_0\cdot O^t n=w\cdot n$. On the clock copies keep the original opposite shutters. The original [round comparison](CHORD.md) uses the unprojected launches.

**Uniform gain in closure.** Use AC with H,J empty. For any rotation through at most $\pi$, let $V$ be the qubit rotation through half that angle. For the symmetric rail vector $|+\rangle$, $|\langle+|V|+\rangle|\ge1/\sqrt2$. Choose its global phase to make the real part $1/\sqrt2$. With $h=(1,1)$ the row $h(\sqrt2 I-V)$ then has norm $\sqrt2$. Choose a unitary $U$ with $hU=h(\sqrt2 I-V)$. The two columns of
$$
 2^{-1/2}\begin{pmatrix}V\\ U\end{pmatrix}
$$
are orthonormal and each sums to one. They extend to a four-seat unitary fixing the uniform vector, with a free phase to set determinant one. The [four-seat synthesis](../sky/directions.md) approximates it by isolated visits. Check H,J vacant. Two such successes implement the desired rotation up to phase with probability $1/4$ independent of input in the limit. A failed helper ends the attempt.

A known bright launch can likewise use the [half-success preparation](../sky/directions.md). Including $q$, this gives limiting angular admission $1/256$ and shutter probabilities
$$
 h_\pm=\frac1{16}\frac{17}{256}(1\pm\sigma_R w\cdot n).
$$
Here $1/4$ is the original XY angular retention and $17/256$ the balanced deep shutter efficiency from [the same words](held.py). For the ideal outer settings $\sigma_R|w|<0.962$, so both probabilities exceed $0.00015$. If each four-seat approximation has operator error at most $\delta$, the clock branch uses three approximations, hence each rate changes by at most $6\delta$ by telescoping contractions and squaring norms. For $6\delta\le0.000075$ the half-log ratio changes by at most $12\delta/0.00015$. The angular branch uses five approximations, giving at most $10\delta$ error per unconditional event. Count all failures and calibrate both shutter rates. There is no claimed short word length or finite exact rotation.

## One receiving register

Add 1600534000 to D,B,A,C,H,J = 782,777,730,731,728,776. Leave a helper hit parked and bypass the word on an initial DB blank. At the terminal trigger use [the fixed permutation](../sky/sky.py) taking AC to DB, HJ to AC and DB to HJ. D tests its seat and, on a miss, tests again after a DB swap. Exactly the AC survivors arrive. On matched independent attempts use D's [record-high clock](../skyflight/README.md) for each shutter, with the same mark law and reset rule. D's half-difference of mean writes is $L(n)=\tfrac12\log(h_+/h_-)$. Measure $L(n_*)$ separately for each setting and report $L(n)-L(n_*)$ on that same register. The ideal subtractions are $\epsilon\operatorname{atanh}(\sigma_R\sqrt{Y-X}/R)$. They leave all slopes unchanged. Repeated launch triggers and the choice of clock are supplied. Matching the origins this way does not date the four launches on a common proper clock.
