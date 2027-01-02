# Which way to look after timing every link

**2a and 2b · OW-26 and OW-27 · bounded Level 202, opening 1486.** Even perfect timing of all 1,425,668 internal transfers in the [prompt comparison](../../../../openRSI/clock/returns/PRIORITY.md) leaves a direction untested. Let 19 measure along the normal to the reconstructed survey plane. A single independent stress bound in that direction would predict a clock difference and an inward radar acceleration. With one more sign check it predicts a change in light angle too.

## Same dispatch, same first arrival

Use the strict dates of the prompt comparison, separate from the [joint lookup](JOINT.md). The six observers 8, 21, 38, 23, 10 and 3 fit a regular hexagon. Put 19 and 40 one edge farther out from 8 and 23 respectively. All registered internal links have length 1/5000. The [replay](normal.py) checks the link list and all 3,859,716 signed entries on 992 settings and 12 grant controls. The books give the order. The comparison supplies the dates and placement.

Here are different reconstructions of exactly those dates. Write t for 19’s proper time extended by the static symmetry. In units with signal speed one, take
$$
 ds^2=-N(z)^2dt^2+dz^2+a(z)^2 d\mathbf{x}^2,\qquad
 N=\cosh(kz),\quad a=\cos(kz),\quad 0\le k\le1,\quad |kz|\le1/4.
$$
All eight observers stay at $z=0$. The first normal derivatives vanish there. Every planar observer is geodesic and every planar light leg remains a light geodesic, with the same local directions and elapsed times for every k.

**No shortcut.** For a causal trip, dots denoting derivatives in t,
$$
 |\dot{\mathbf x}|\le(N/a)\sqrt{1-\dot z^2/N^2}
 \le 1+2k^2z^2-\dot z^2/4 .
$$
Indeed $N/a\le(1+k^2z^2)/(1-k^2z^2/2)\le1+2k^2z^2$ and $Na\le2$. A trip starting on the plane satisfies $\int_0^T z^2dt\le(T^2/2)\int_0^T\dot z^2dt$. A competitor with $T\le1/5000$ cannot leave the slab since $|\dot z|\le2$ inside. Its planar advance is at most T, strictly less on an excursion. Thus no waiting or change of dispatch is needed to hide the difference.

These are distinct even under ordinary energy inequalities. For zero cosmological term the static Einstein reading gives, with $x=kz$,
$$
 \kappa(\rho,p_\parallel,p_z)
 =k^2(2-\tan^2 x,\ -\tan x\tanh x,\ \tan^2 x-2\tan x\tanh x).
$$
Here $p_\parallel$ is either in-plane pressure. Density dominates each absolute pressure, and the active sum is nonnegative since $|\tan x|<1/3$ and $|\tanh x|\le1/4$. At 19 the pressures vanish and $\kappa\rho=2k^2$. This computes the sources the alternatives would require. Neither value has been measured by the transfer books.

## A source reading sufficient for three predictions

Keep the static metric form, reflection symmetry and $N(0)=a(0)=1$. Drop the explicit profiles. Work on a regular normal segment with positive N and a. Measure radar range $L=\int_0^z dz/N$ by an immediate reflection timed at 19. Use the same segment, orthonormal stress readings and independent coupling throughout.

With $H=a'/a$ and primes denoting z derivatives, the time, planar and normal Einstein components give
$$
 \kappa\rho=-2a''/a-H^2-\Lambda,\quad
 \kappa p_\parallel=N''/N+a''/a+HN'/N+\Lambda,\quad
 \kappa p_z=2HN'/N+H^2+\Lambda .
$$
Consequently the **only source combination needed for the lower bounds** is
$$
 B=\frac{\kappa}{2}(\rho+2p_\parallel-p_z),\qquad
 N''/N=B+H^2 .
$$
The cosmological term cancels. A certified lower bound $B\ge b^2>0$ on the segment suffices. With component errors subtract half the sum of their absolute bounds weighted 1, 2, 1 from the bound on B. Bounds on B must come from independent source measurements and the balance implication. Inferring them from the two target readings would be circular.

Put $w=\log N$ as a function of radar range. Then $dw/dL$ is $dN/dz$, and $d^2w/dL^2\ge b^2 e^{2w}$. With zero starting value and slope, comparison with $-\log\cos(bL)$ gives the following for $0<bL<\pi/2$. For instance multiply by the nonnegative first derivative and integrate to get $(dw/dL)^2\ge b^2(e^{2w}-1)$, then integrate once more.

* **Clock comparison.** A supported receiver at L times the gap between two signals sent by 19. The receive interval divided by the send interval is $N\ge\sec(bL)$.
* **Release.** Release a probe there from rest. Its initial inward radar acceleration on 19’s clock is $-d^2L/dt^2=dN/dz\ge b\tan(bL)$. The initial coordinate acceleration is $-NN'$ by the geodesic equation. Range conversion cancels the first factor.
* **Light angle.** If $\kappa\rho+\Lambda\ge0$ too, then $H'=-(\kappa\rho+\Lambda+3H^2)/2\le0$ so $a\le1$. Send an oblique ray to a row of supported receivers at the same depth. For a ray reaching that row, conservation of transverse momentum divided by energy fixes $a\sin\theta/N$, with angles measured from the local normal. Thus $\sin\theta_{\rm receive}/\sin\theta_{\rm send}=N/a\ge\sec(bL)$. Use a nonzero incidence angle and compare the static frames aligned along the normal.

**Numerical control.** In the $k=1$ example $B=1-\tan^2 z>(14/15)^2$. At $L=1/5$ the clock ratio must exceed 1.017 and the inward acceleration 0.176 in the chosen units. Direct integration gives $kL=\arctan(\sinh(kz))$, ratio $\sec(kL)$ and acceleration $k\tan(kL)$, here between 1.020 and 1.021 and between 0.202 and 0.203 respectively. The flat control gives one and zero. Both fit the entire planar comparison.

## One signed measurement on part of the path

In a Maxwell description, write E and M for the **total** electric and magnetic readings in local orthonormal units with energy density $(|E|^2+|M|^2)/2$. Since $p_i=\rho-E_i^2-M_i^2$, the contribution to B is exactly $\kappa(E_z^2+M_z^2)$. This includes interference. The other contributions to B, including any balance error, must have nonnegative sum throughout. A count of arrivals alone gives no such guarantee. A ray travelling normally can have positive intensity and zero contribution to B. The [paired contacts at 10](../../../../openRSI/phase_marks/COHERENT.md) do not establish a normal component over a segment.

Have supported receivers between radar ranges r and s report their signed normal electric readings to 19. Use a common orientation and static calibration. Suppose the absolute value of their integral $\int_r^s\sqrt{\kappa}\, E_z\,dL$ is at least J after bounding measurement, coverage and quadrature error, with $0\le r<s<L$. No specified field profile or lower bound at every point is needed. Since $w\ge0$, integrating $d^2w/dL^2\ge\kappa E_z^2$ and applying Cauchy’s inequality gives
$$
 \boxed{-d^2L/dt^2\big|_{\rm release}\ge J^2/(s-r),\qquad
 \log N(L)\ge(L-s)J^2/(s-r).}
$$
This also bounds the log sine ratio under the same area sign condition. A zero signed integral leaves cancellation possible.

**Check on the curved example.** At $k=1$ a static electric component $\sqrt\kappa E_z=1/(2a^2)$ has constant flux per planar coordinate area. Its contribution $1/(4a^4)$ stays below $1-\tan^2 z$, leaving positive residual B. The residual stress is allowed in this example. At $r=0,s=1/10,L=1/5$ one can use $J=1/20$. The lower bounds are $1/40$ and $1/400$ respectively. This exercise supplies the component to test the implication. The signed transfer books contain no such integral.

Run **python3 -IBS normal.py**. The open test is to record B or bound it over this same segment, establish the static symmetry and Einstein balance from the observers’ comparisons, and check a normal return or a release. A bound at the centre alone cannot certify a finite segment. This test gives no inverse-square exterior, unfitted coupling or calibrated astronomical deflection.

[A planar measurement](VOLTAGE.md#what-a-voltage-in-the-plane-could-predict) also suffices under two stress bounds. A new probe distinguishes a lasting response from a difference in past payments.
