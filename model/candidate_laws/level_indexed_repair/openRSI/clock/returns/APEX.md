# When must a freely launched probe come back to 19?

**2a and 2b · OW-26 and OW-27 calibration · Level 202, opening 1486.** Observer 19 launches a slow massive probe perpendicular to the surveyed plane and detects its first return. Use only 19's proper clock for this interval. A lower bound on a signed electric measurement over **part** of the trajectory suffices for a deadline. In the numerical example the probe must be back before the next receipt at 19. A uniform source bound gives a different deadline independent of launch speed.

The [planar controls](../../../experiments/tidal_shape/registration/sky/NORMAL.md#same-dispatch-same-first-arrival) fit all 1,425,668 internal transfers on the eight signed books, including the twelve grant controls. They put 19's receipt period at 12 in the chosen units. The two extensions with $k=0,1$ agree even on first light along the links. An unbounded flat extension permits a freely escaping probe. The curved extension returns the proposed launch in $\pi$ units. These are predictions for a follow-up. The books give no measured absolute period, normal launch, field integral or return.

## Conditions and clocks

Use the [static reflection-symmetric reconstruction](../../../experiments/tidal_shape/registration/sky/NORMAL.md#a-source-reading-sufficient-for-three-predictions)
$$
 ds^2=-N(z)^2dt^2+dz^2+a(z)^2d\boldsymbol{x}^2
$$
with $N=a=1$ and both normal derivatives zero on the plane. Time t extends 19's proper clock by the assumed static symmetry. Let $L=\int_0^z dz/N$ be 19's one-way radar range for prompt reflection and $w(L)=\log N$. With primes on N and a denoting z derivatives, put
$$
 B=\frac{\kappa}{2}(\rho+2p_\parallel-p_z),\qquad
 C=N''/N=B+(a'/a)^2,\qquad
 w_L=N',\quad w_{LL}=C e^{2w}.
$$
The middle equality uses the Einstein balance on this same domain. The source must be independently measured and the coupling established. Assume a regular slab with $C\ge0$ through the stated coverage, including the watch time. Then w is convex and nondecreasing from zero.

Release from 19 at measured outward speed $0<v<1$ in local light units and put $E=(1-v^2)^{-1/2}$. Assume a freely falling massive test body, negligible recoil, no transverse velocity and no other forces. Static energy conservation gives $N^2 dt/d\tau=E$. Timelike normalization yields
$$
 \left(\frac{dL}{dt}\right)^2=1-e^{2w}/E^2 .
$$
If w reaches $\log E$ by the end of the slab there is a first turning range $L_*$ there, with strictly positive $w_L$. The probe turns inward by the geodesic equation. The two legs take equal time on 19's clock. The launch-to-return interval is
$$
 \mathcal T(E)=2\int_0^{L_*}\frac{dL}{\sqrt{1-e^{2w(L)}/E^2}} .
$$
Exclude any echo delay from this mechanical interval. Bound the actual launch and return detection latencies separately.

## A reading on only part of the slab

Use the [signed normal field implication](../../../experiments/tidal_shape/registration/sky/NORMAL.md) with $B\ge\kappa E_z^2$ throughout, in the stated Maxwell units with the other contributions bounded. Require
$$
 \left|\int_r^s\sqrt\kappa E_z\,dL\right|\ge J>0,\quad
 c=\frac{J^2}{s-r},\qquad 0\le r<s .
$$
Carry calibration, sampling, orientation and coverage errors into J. From $w_{LL}\ge\kappa E_z^2$ and Cauchy–Schwarz, $w_L(s)\ge c$. Therefore a regular measured slab extending to $L_{\max}=s+\log E/c$ suffices. If the probe turns before s the bound still holds. No piece of the probe trajectory need be observed between launch and return.

Convexity places w below the chord $L\log E/L_*$ up to the turning point. Insert the chord into the time integral. Setting $y=E\exp(-L\log E/L_*)$ gives
$$
 \boxed{\mathcal T(E)\le 2L_*\frac{\operatorname{arcosh}E}{\log E}
 \le 2\left(\frac{s}{\log E}+\frac1c\right)\operatorname{arcosh} E.}
$$
A stronger field can move the turning point. The chord compares profiles ending at **their own** turning points.

**A receipt to reserve.** Use the proposed $P=12$ and launch at receipt 1 of 19, reserving receipt 2. Take $v=60/901$, $r=0$, $s=1/10$ and $J=1/20$ on a slab reaching $1/5$. Then $E=901/899$, $\operatorname{arcosh}E=\log(31/29)$ and $c=1/40$. Using $(x-1)/x\le\log x\le x-1$ for $x\ge1$ gives $L_{\max}<1/5$ and
$$
 \mathcal T(E)<\frac{1530799}{130355}<11.744 .
$$
Even a total delay of $1/4$ permits detection before receipt 2. If the certified J were halved, this coverage test would fail. A missing detection excludes the combined premises only with a working detector, an independently measured gap, the indicated launch and the field bound on the same preparation. For uncertain launch speeds bound the formulas over their whole interval.

## A uniform bound and the equality case

Suppose instead $C\ge b^2>0$ through $L=\arccos(1/E)/b$. For example $B\ge b^2$ suffices. Multiply the inequality for $w_{LL}$ by $2w_L$ and integrate to obtain $w_L\ge b\sqrt{N^2-1}$. Thus $dL/dN\le1/(bN\sqrt{N^2-1})$. Integrating to N = E verifies the stated coverage. Inserting this inequality into the return integral gives
$$
 \mathcal T(E)\le \frac{2E}{b}
 \int_1^E\frac{dN}{N\sqrt{N^2-1}\sqrt{E^2-N^2}}
 =\frac{\pi}{b}.
$$
Set $N^2=1+(E^2-1)\sin^2\theta$ and then integrate in $\tan\theta$. The same upper time works at every speed with the required coverage. On the explicit $k=1$ example the weaker $B\ge(14/15)^2$ already gives a time below $7/2$ for the numerical launch. In fact $C=1$ there.

**One equality fixes an interval.** If the time equals $\pi/b$ exactly, the positive weight forces equality in $dL/dN$ throughout the traversed interior by continuity. Consequently $N(L)=\sec(bL)$ up to the turn. This predicts the clock ratios of every supported receiver in the interval and the **same return time at every lower positive launch speed**. If the bound came from $B\ge b^2$ this also forces $a'=0$ and $B=b^2$ there. With a time uncertainty retain the integral constraint. Near equality alone need not bound a pointwise second derivative.

## A second way to predict the clock comparison

Send a light ray and an oblique massive probe with known local launch speed v to supported detectors on the same normal layer. Allow different horizontal positions. For each define $g_v=(\sin\theta_{\rm send}/\sin\theta_{\rm receive})^2$, angles measured from the normal, and write $g_1$ for light. Require nonzero angles and arrivals with positive momentum. Conservation of transverse momentum and static energy gives
$$
 g_v=a^2\left(1+\frac{N^{-2}-1}{v^2}\right),\qquad g_1=a^2/N^2 .
$$
Indeed the local spatial momentum of the massive probe in rest-mass units changes from $Ev$ to $\sqrt{E^2/N^2-1}$, and multiplying the transverse component by a gives the conserved momentum. Eliminate a to predict
$$
 N^2=1+\frac{1-g_v/g_1}{v^{-2}-1},\qquad a^2=g_1N^2 .
$$
This determines the ratio of receive to send periods for two repeated signals without using that reading in the fit. Near light speed the inference becomes sensitive to errors. Light alone cannot separate the two factors. For example the endpoint pairs $(N,a)=(1,9/11),(11/10,9/10)$ agree on $g_1$ and differ at $v=4/5$.

Run **python3 -IBS apex.py** for the [rational controls](apex.py) including the source identity and the two angle readings. The static assumption, independently measured stress, launch calibration and identification of a freely moving body remain physical premises. The [increasing plane](SWEEP.md) uses a different symmetry and a different source test.
