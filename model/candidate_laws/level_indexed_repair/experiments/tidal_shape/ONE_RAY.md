# One oblique ray can fix a whole band

**2b · OW-26 and OW-27 · Conditional theorem.** Three stationary observers can replace the [three ring measurements](RIGIDITY.md) with local bearings and two angular sweeps of one ray. A sufficiently small, **nonzero** launch angle works. No limit of neighbouring rays is needed. The result predicts a release and a second ray. It requires independent support for static spherical geometry and both null convergence signs. These optical readings remain to be established on the reference law.

## What the three observers report

Assume a smooth static spherical account on the entire band. Use light speed one, measure lengths in A's areal radius and normalize static clock comparisons to A, so $R_A=N_A=1$. Place C at $R=c$ and B at $R=b$, with $1<c<b$. Match the same direct outgoing light ray at all three stations. Require geodesic propagation, no radial turn, a common registered plane, calibrated local radial frames and no change of direction by the intermediate detector.

Let $s_i$ be the sine of the angle from the outward radial direction at i, $s=s_A\in(0,1)$. Measure the radius ratios independently, or use the reception to emission interval ratios $n_i=N_i/N_A$ of repeated pulses along this stationary path, with calibrated or cancelling delays. Conservation of angular momentum divided by energy gives $R_i=n_i s/s_i$. If radii are supplied independently, reserve the interval ratios for a check.

The local readings determine three values of $W=N^2/R^2$, namely $W_i=(s_i/s)^2$. The other readings are $L_1=\Delta\phi_{AC}/s$ and $L_2=\Delta\phi_{CB}/s$, with $L=L_1+L_2$. The sweeps are the unwrapped azimuths between the stations around the centre. Use independent registration of those positions. A difference of local incidence angles alone does not give a sweep.

## Test a reference profile

Fit the three values by
$$
 W_*=\frac{a}{R^2}+\frac{d}{R^3}+q,\qquad
 h_*=\sqrt a,\qquad M_*=-d/(2a),\qquad \lambda_*=-q/a.
$$
The coefficients are unique since $x^{2/3}$ is strictly concave in $x=R^{-3}$. Require $a>0$ and $0<W_*<1/s^2$ throughout. Write $I_1=[1,c]$, $I_2=[c,b]$, $d\nu=dR/R^2$ and $\kappa(W)=(1-s^2W)^{-1/2}$. Check **both** sweeps,
$$
 L_i=\int_{I_i}h_*\kappa(W_*)\,d\nu .
$$
Compute the following numbers from the comparison,
$$
 \begin{aligned}
 U&=\max(1,W_B+L^2),& \chi&=\sqrt{1-s^2U},\\
 Z_*&=h_*(3M_*-R),& K&=\max(|Z_*(1)|,|Z_*(b)|),\\
 Q&=(b^2/\chi)\max(L_1/L_2,L_2/L_1).
 \end{aligned}
$$
Require $1-s^2U>0$ and
$$
 \boxed{3s^2L(6+4Q)(K+b^2L)/\chi^2<1.}
$$
This is sufficient. For a fixed regular reference profile and stations, the sweeps divided by s have positive finite limits as s goes to zero, so the left side tends to zero.

## Why these readings suffice

Use the [band identities](RIGIDITY.md#why-the-tests-work) with $F>0$, $N>0$ and primes denoting derivatives in $R$. Here $F$ is the change of areal radius per unit proper radial distance and $j=1-F^2+RF^2N'/N$. Set $h=N/F$, $Z=hR(j-1)$. The two signs $H\le0$ and $e\le0$ give
$$
 h'/h=-H/(RF^2)\ge0,\qquad Z'=-h(1+e)\ge-h,\qquad W'=2hZ/R^4 .
$$
The null condition and conserved impact parameter s give $d\phi/s=h\kappa(W)\,d\nu$. The starred functions obey these equations with $H=e=0$.

**Bound both profiles.** At any interior maximum of W, say at $R_0$, Z vanishes. Integrate $Z'\ge-h$ to the right. Then
$$
 W(R_0)-W_B\le
 2\int_{R_0}^b\frac{h(t)}{t^4}\int_{R_0}^t h(y)\,dy\,dt
 \le\left(\int_{R_0}^b h\,d\nu\right)^2\le L^2 .
$$
The second step uses $t^{-4}\le t^{-2}y^{-2}$ for $y\le t$. The same argument works for $W_*$. Thus both are at most U and both angular factors lie in $[1,1/\chi]$.

**Use the measured sweeps.** Put $D=\sup|W-W_*|$, $u=h-h_*$, $m=\int|u|\,d\nu$, and $\delta=s^2 D/\chi^2$. Write $\kappa_*=\kappa(W_*)$. Rationalizing the difference gives $|\kappa_*-\kappa(W)|\le\delta\kappa(W)$. Equal sweeps therefore give
$$
 \left|\int_{I_i}\kappa_* u\,d\nu\right|\le\delta L_i .
$$
The function u is nondecreasing. If $u(c)\ge0$, the right integral bounds $u(c)\le\delta h_*$ and the weighted positive part on the left costs at most $\delta L_1$. Hence the weighted absolute integral on the left is at most $3\delta L_1$. When $u(c)\le0$, interchange sides and signs. As $\kappa_*\ge1$,
$$
 m\le3\delta L .
$$

**Use the three bearings.** Define $d\mu=h\,dR/R^4$ and
$$
 Y=Z-Z_*+\int_1^R u(t)\,dt .
$$
Then $Y'=-he\ge0$ and
$$
 \tfrac12 d(W-W_*)=Y\,d\mu+Z_*u\,d\nu/R^2
                -\left(\int_1^R u(t)\,dt\right)d\mu .
$$
The last two terms together have total variation at most $B_0=(K+b^2 L)m$, since $Z_*$ is affine and $\int d\mu\le L$. The three endpoint matches give $|\int_{I_i}Y\,d\mu|\le B_0$ on each segment. Also $\chi L_i/b^2\le\mu(I_i)\le L_i$, so the ratio of segment masses in either order is at most Q.

If $Y(c)\ge0$, the right segment bounds $Y(c)\mu(I_2)\le B_0$. The positive part on the left then costs at most $QB_0$. Interchanging sides and signs handles $Y(c)\le0$. Hence $\int|Y|\,d\mu\le2(1+Q)B_0$. Integrating the differential identity from A gives
$$
 D\le(6+4Q)B_0\le\frac{3s^2L(6+4Q)(K+b^2L)}{\chi^2}D .
$$
The test forces $D=m=0$. Throughout the band,
$$
 F^2=1-2M_*/R-\lambda_*R^2,\qquad N=F/F_A.
$$

## A held check and a control

For a probe following a timelike geodesic from rest, the predicted initial inward areal acceleration is $-d^2R/d\tau^2=M_*/R^2-\lambda_*R$ with $\tau$ on its own clock in the stated units. Predict a second sweep at a different launch angle using the same profile. The [independent source test](DISPLACED.md) is still required to explain the strength. For the [clock and fall comparison](../../openRSI/phase_marks/FALL.md) a near-tangential pilot is a separate reading.

Drop the convergence conditions and multiply the flat metric by $\Omega^2$ with $\Omega=1$ near A, C and B and a smooth positive bump between stations. Keep the bump small enough that $\Omega R$ increases. The areal radius becomes $\Omega R$, the lapse becomes $\Omega$, and the optical paths, station clocks and station bearings are unchanged. A release on the rising flank has nonzero inward acceleration. Here $N/F$ returns to its initial value after varying, violating the radial sign. Even exact agreement on the ray does not establish that sign.

## How much error can the comparison tolerate?

Fix any admissible readings of the three bearings and two radius ratios. Refit the starred coefficients for **each** such choice and combine the resulting intervals. The following bounds apply separately to each choice. If any compatible fit fails the hypotheses, the data alone cannot use this test to exclude it.

Let $P_i$ be the two predicted integrals and $P=P_1+P_2$. Suppose $|L_i-P_i|\le\epsilon P_i$ with $0\le\epsilon<1$. In the definitions of U and $\chi$ replace L by $L_+=(1+\epsilon)P$. In Q use the upper ratio $(1+\epsilon)\max P_i/[(1-\epsilon)\min P_i]$. Put
$$
 C=(6+4Q)(K+b^2 L_+),\qquad \gamma=3s^2L_+C/\chi^2 .
$$
With $\gamma<1$ set $\alpha=\epsilon/(1-\gamma)$. In the sweep argument the bound on the signed integral of u becomes $[\epsilon+(1+\epsilon)\delta]P_i$. The bearing argument is unchanged with $D\le C m$. Substitution therefore gives
$$
 m\le3P\alpha,\quad D\le3CP\alpha,\quad
 |h(c)-h_*|\le h_*\alpha.
$$
Since $Y$ is monotone its middle value lies between the two segment means. Consequently
$$
 |Z(c)-Z_*(c)|\le
 \left[\frac{(K+b^2L_+)b^2}{\chi(1-\epsilon)\min P_i}+b^2\right]m.
$$
For $\alpha<1$ use these intervals directly in the initial acceleration
$a_C=N_C^2/(c h(c)^2)+Z(c)/(c^2 h(c))$. This bounds the release **at C**. No uniform derivative estimate up to the two ends is implied.

For another outward launch with sine t, require $\beta=\sqrt{1-t^2U}>0$. The same angular-factor bound with t in place of s gives
$$
 |\Delta\phi(t)-\Delta\phi_*(t)|\le
 t\left(\frac{m}{\beta}+\frac{t^2 D L_+}{\beta^3}\right).
$$
This uses the integral of $|u|$ and $\int h\,d\nu\le L_+$. For a repeated stationary pulse from A to any radius R in the band, the squared interval ratio is within $R^2 D$ of the fitted value. At the three stations this ratio follows directly from the matched bearings and surveyed radii.

**Resolution example.** Use exact stations $c=4/3,b=2$ and bearings from $M_*=19/200$, $\lambda_*=0$, $s=1/20$. Let both sweeps have relative residual at most $10^{-5}$. [Rational enclosures](one_ray.py) give $\gamma<0.382$, inward acceleration at C in $[0.05254,0.05434]$ and the second sweep for $t=1/2$ in $[0.30189,0.30247]$ radians. A straight ray with the same radial survey and launch sweeps less than 0.271 radians. The script integrates the power series in $t^2W_*$ after setting $z=1/R$. The omitted coefficients of $(1-x)^{-1/2}$ lie between zero and one, and $W_*\le1$ in this example, so a geometric tail suffices. Run **python3 -IBS one_ray.py**. These inputs test resolution on a synthetic profile. They give no observed strength or claim of a measured ray on the law.
