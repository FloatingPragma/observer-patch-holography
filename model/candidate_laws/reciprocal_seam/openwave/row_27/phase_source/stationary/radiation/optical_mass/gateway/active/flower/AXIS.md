# What the marker records when the encounters share a shaped circulation

**A coherent seven-face circulation removes the divergent contribution on a lattice axis.** The sum of the marker's displacements over all positive lags has a definite inverse-square coefficient. On the same receiver, two senders matched for exchanged quadratic field work give coefficients differing by a factor of about **3.496**. Work alone therefore leaves the strength of this comparison undetermined.

Use the [two-exit comparison](../NOTE.md) and the [lag experiment](../ASYMPTOTICS.md). A changes the sender's colour from blue to red. On fresh copies B waits $n$ paired records on the calibrated c6 clock, makes one encounter at a sampled address of the real marker packet, permits one translation exposure and reads the centre. B sums the differences of the means for $n=1,2,\ldots$. Keep both sender exits. Use the blank and independent, fixed finite ticket distributions. Take the plane limit before the sum over ages, then let the integer separation $R$ increase along a lattice axis. Lengths here are face pitches.

The [shaped encounter](word.py) must write or read the **whole** pattern in the same two alternatives, with all other registers restored as in the two-exit identity. The proof takes this and the blank visibility of the specified receiver as inputs. It does not apply to a lottery of face locations. It uses the free c2 recurrence between encounters and the translation-band first moment at B.

## An exact finite identity

Write $H$ for the triangular Laplacian and $F=8I-H$. The pattern $F\delta_0$ has weight two at the centre and one at each of the six neighbours. With dual coordinates $p=k_1,\ \eta=k_2-p/2$ the Fourier factors are
$$
 \lambda=6-2\cos p-4\cos(p/2)\cos\eta,\qquad
 m=8-\lambda=4z(z+\cos\eta),\qquad z=\cos(p/2).
$$
Let $G_n$ be the magnetic response to one unit face circulation. Its initial values are $G_0=0,\ G_1=-hH\delta_0$, with $h=1/3$. Oddly extend it through zero. The recurrence $G_{n+1}+G_{n-1}=(2I-h^2H)G_n$ proves
$$
 \boxed{F G_n=9G_{n-1}-10G_n+9G_{n+1}.}
$$
By translation invariance and symmetry each shaped endpoint contributes one such factor. Thus the finite response for two shaped endpoints uses the five consecutive weights $(81,-180,262,-180,81)$. A sender of doubled point weight with a shaped receiver uses twice the three consecutive weights. These are identities between readings on independent copies. No future record is used to drive an earlier one.

For example, at any fixed site write $g_n=G_n$ and $T\ge1$. The square sum for one factor obeys
$$
\begin{aligned}
 \sum_{n=1}^T (FG_n)^2
 &=262\sum_{n=1}^T g_n^2+81(g_{T+1}^2-g_T^2-g_1^2)\\
 &\quad-360\sum_{n=1}^{T-1} g_n g_{n+1}-180g_Tg_{T+1}
       +162\sum_{n=1}^{T-1}g_n g_{n+2}.
\end{aligned}
$$
These finite identities hold also on a compatible periodic chart.

## The coefficient and its calibration

Use a combined response $\gamma F^a G_n$ with $a=1,2$ and fixed real multiplier $\gamma$. Set $\omega=2\arcsin(\sqrt\lambda/6)$, $b=h\lambda/\sin\omega$ and $d=\omega_{\eta\eta}(p,0)=2h^2\cos(p/2)/\sin\omega$. The integral below uses the **extended** line $\eta=0,\ 0<p<2\pi$. It includes the upper band once for each of its two distinct pairs of stationary points.
$$
 A_a=\int_0^{2\pi}\frac{b^2(8-\lambda)^{2a}}{8\pi^2|d|}\,dp .
$$

| Factors $a$ | $0<p<\pi$ | $\pi<p<4\pi/3$ | $4\pi/3<p<2\pi$ | Total $A_a$ |
|---:|---:|---:|---:|---:|
| 1 | 6.52668810 | 1.09979016 | 0.65173927 | 8.27821753 |
| 2 | 114.53567239 | 0.72454632 | 0.49941786 | 115.75963658 |

Write $X_n$ for the red-minus-blue displacement, positive outwards. Keep the [packet, phase convention and draws](../ASYMPTOTICS.md#what-is-summed). In particular $U=\sum_{z,e}e_x^2\psi_z\psi_{z+e}$, over the three undirected bond directions, is positive. Let $M_2$ be the sender's signed second moment of the charge turns and $J_2=\sum_j p_j w_j^2 V_B^{w_j^2}$ the receiver's unsigned visibility-weighted moment, using the **actual** one-unit blank visibility $V_B$ for that receiver. Put $S=\sin h,\ C=\cos h,\ \kappa=18,\ D=3,\ N=121$. Then
$$
 \boxed{\lim_{R\to\infty} R^2 \sum_{n\ge1}X_n
   =\frac{h C S^2 M_2 J_2}{2\kappa^2 D^2 N}\,U\,\gamma^2 A_a .}
$$
The [replay](response.py) uses $M_2=-16$ and $J_2=16V_B^{16}$. The sign is inward for positive excess exchanged work. Indeed for sender shape $f$ the work difference is
$$
 \Delta W=-\frac{h S M_2}{2\kappa D}\,\langle f,Hf\rangle.
$$
For $F\delta_0$ six inner bonds and eighteen outer bonds have unit difference. For $2\delta_0$ six bonds have difference two. Both give 24. Keep $F\delta_0$ at B and the same tickets, draws and packet. The former sender gives $(a,\gamma)=(2,1)$, the latter $(1,2)$. For $M_2\ne0,\ J_2>0$ the first coefficient divided by the second is $A_2/(4A_1)\simeq3.49591069$. This control matches the quadratic field work. It makes no assumption of equal controller costs, phase-generator prices or inertial masses.

An exact bound distinguishes the coefficients without relying on the decimal table. Substituting $z=\cos(p/2)$ gives
$$
 \frac{\pi^2 A_a}{9}=16^a\int_{-1}^1
 (1-z)|z|^{2a-1}
 \sqrt{\frac{(1+z)^{4a-1}(2+z)^3}{7+z+z^2}}\,dz .
$$
On the 32 equal subintervals every individual factor is monotone, with the turning points $-1/2$ and $0$ at partition boundaries. The following rational sums round the square root outwards. They prove $\pi^2 A_1/9<12$ and $\pi^2 A_2/9>80$.

~~~python
from fractions import Fraction as F
from math import isqrt

def bound(a, upper):
    total = F(0)
    for j in range(-16, 16):
        x, y = F(j, 16), F(j + 1, 16)
        r, t, pick, div = (x, y, max, min) if upper else (y, x, min, max)
        d = div(7 + x + x*x, 7 + y + y*y)
        v = (1+t)**(4*a-1) * (2+t)**3 / d
        w = F(isqrt(int(v * 10**8)) + int(upper), 10**4)
        total += (1-r) * pick(abs(x), abs(y))**(2*a-1) * w
    return total * 16**a / 16

assert bound(1, True) < 12 and bound(2, False) > 80
~~~

## Proof for the complete age sum

For axial offset $z=(i,j)$ put $x_z=i+j/2$, so that $k\cdot z=p x_z+\eta j$. In the proof $z$ as a site label is distinct from $\cos(p/2)$. Define
$$
 \rho_{R,z}(\nu)=\int
 e^{-i[p(R+x_z)+\eta j]} b\,m^a\,\delta(\nu-\omega)\,
 \frac{dp\,d\eta}{(2\pi)^2},\qquad
 P_{R,z}=\sum_{n\ge1}[(F^aG_n)((R,0)+z)]^2.
$$
The integral covers one reciprocal torus. Inversion makes the density real. The singularities at the isolated saddles are at most logarithmic, and the multiplier vanishes there. Sine Parseval gives $P_{R,z}=(\pi/2)\int_0^\pi|\rho_{R,z}|^2\,d\nu$. This finite total also justifies the Abel limit at fixed $R$.

**The marker difference.** Write $\mathcal B P=\sum_z q_z P_{R,z}$ with
$$
 \mathbf q_z=\psi_z\sum_e e\,(\psi_{z-e}-\psi_{z+e}),\qquad q_z=(\mathbf q_z)_x .
$$
Reindexing gives $\sum q_z=0,\ \sum x_z q_z=U$. More is true. The packet is invariant under rotation by $120^\circ$, and $\mathbf q_z$ transforms as a vector under that rotation. Each corner $\pm K$, $K=(4\pi/3,0)$ in $(p,\eta)$, is fixed modulo the reciprocal lattice by the rotation. Hence
$$
 L(k)=\sum_z q_z e^{-ik\cdot z}=0\quad\text{at }k=0,\ K,\ -K .
$$
Indeed the vector sum at each such frequency must be rotation invariant. Also $2K\equiv-K$. This is the cancellation used below. A point reading of the squared response alone does not have it.

**Regular frequencies.** Away from $\lambda=0,8,9$, a horizontal stationary point on a contour requires $\omega_\eta=0$. The line $\cos(p/2)=0$ belongs to level 8. The other alternatives $\eta=0,\pi$ are covered by shifting $(p,\eta)$ by the reciprocal vector $(2\pi,\pi)$ and using $\eta=0$ on $-2\pi<p<2\pi$. The positive roots are
$$
 p_1=2\arccos[(-1+r)/2],\qquad
 p_2=2\arccos[(-1-r)/2],\qquad r=\sqrt{9-\lambda}.
$$
Use $p_1$ throughout, $p_2$ only for $0<r<1$, and their negatives. Put $v=\omega_p$. At each root $p$ the contour has $p''(\eta)=-d/v$ at zero. Stationary phase with $R'=R+x_z$ gives the contribution
$$
 \frac{b m^a\, e^{-iR'p+i\pi\,\mathrm{sign}(d/v)/4}}
 {(2\pi)^{3/2}\sqrt{R'|vd|}}
 \left(1+\frac{i c_j}{R'}+O(R'^{-2})\right)
$$
with real $c_j$ depending on the root and frequency. Reflection permits replacing the transverse exponential by $\cos(j\eta)$ in a symmetric local patch. The first correction to the squared magnitude of this single term therefore vanishes. For the two signs of each root the diagonal contribution after multiplying by $\pi/2$ and changing $d\nu$ to $|v|\,dp$ is precisely the integrand of $A_a$ divided by $R'$. Applying $\mathcal B$ leaves $-U A_a/R^2$ after summing all intervals, provided the other terms are negligible.

Products between different roots have phases $2p_i$ or $p_1\pm p_2$ up to sign. In the interior their derivatives never vanish. Indeed the slopes of $p_1,p_2$ in $r$ have opposite signs and $|p_2'|>|p_1'|$ for $0<r<1$. Use a smooth partition across the frequency ranges. Away from the endpoints repeated integration by parts removes these products. We next give the endpoint estimates required to justify the same conclusion for the packet.

**The upper edge.** At $\lambda=9$ the two maxima on the reciprocal torus are nondegenerate. For $r$ small, scale $k=\pm K+r u$ in each valley. The coarea measure in the angular chart is smooth and bounded down to $r=0$ since the area Jacobian cancels the delta-function scale. The scaled circles deform smoothly, with uniformly nondegenerate horizontal extrema. Also $d\nu$ in absolute value is a smooth positive factor times $r\,dr$.

Apply stationary phase to the *product* of contours after forming the packet difference. The extra amplitude $L(k-l)$, for frequencies $k,l$ on those contours, is $O(r)$ together with all fixed-order angular derivatives, by the corner cancellation above. For $r<1/R$ the whole contribution is thus $O(R^{-3})$. For $r\ge1/R$ use the first two product terms with parameter $Rr$. The integrated remainder is bounded by
$$
 C\int_{1/R}^{r_0}r\,dr\ r(Rr)^{-3}=O(R^{-3}\log R).
$$
The second product coefficient times $d\nu$, after removing $R^{-2}$, is bounded in $dr$. For distinct roots it tends to zero upon phase integration, by integrability and monotonicity on the open interval. On the diagonal it is exactly the $-U$ correction from the preceding calculation, which agrees pointwise for every $r>0$.

In the first product term the measure after removing $R^{-1}$ is smooth in $dr$. For phases $2p_i$ or $p_1-p_2$ the packet amplitude vanishes at zero and the phase derivative there is nonzero. One integration by parts and decay of the resulting integrable Fourier transform give $o(R^{-1})$ before the common $R^{-1}$. The delicate pair has phase
$$
 p_1+p_2=2K_x+\frac{2}{3\sqrt3}r^2+O(r^4).
$$
Here $L((p_1+p_2,0))=O(r^2)$. Changing variable to $p_1+p_2-2K_x$ gives a vanishing amplitude of order the square root of that variable, with integrable derivative. The same decay follows. Without the packet zero the quadratic endpoint phase could instead contribute at order $R^{-3/2}$ to the unweighted square sum. A zero at level 8 alone does not justify discarding the upper edge.

**The saddle level.** Write $u=8-\lambda$. The region $|u|<R^{-3/4}$ contributes $O(R^{-9/4}\log^2 R)$ even without using the packet, by the logarithmic density bound times $m^{2a}$. On the rest of a small fixed neighbourhood the required contour estimates follow from $u=4z(z+\cos\eta)$ with $z=\cos(p/2)$.

* Near $z=0$ with $|\cos\eta|$ bounded below, solve for $z$ smoothly. Near $p=\pi$ the phase $(p-\pi)/u$ extends smoothly with leading term $-1/(2\cos\eta)$, and similarly at $-\pi$. The reduced phase has nondegenerate extrema at $\eta=0,\pi$. The stationary parameter is $R|u|$.
* Where both $z$ and $\cos\eta$ are small, solve $\cos\eta=u/(4z)-z$. The coarea amplitude before the factor $u^a$ is $O(1/|z|)$ with each further derivative costing $O(1/|z|)$, and $|z|\gtrsim |u|$. The horizontal phase has nonzero derivative in $z$. Repeated integration by parts bounds the contour contribution by $C_N |u|^a(R|u|)^{-N}$ for every positive integer $N$.
* At the remaining saddle $p=0,\eta=\pi$, one has $u=2(\eta-\pi)^2-p^2/2+O((|p|+|\eta-\pi|)^4)$. Scale both coordinates by $\sqrt{|u|}$. In a fixed sufficiently large scaled patch the coarea amplitude is bounded and smooth in $\sqrt{|u|}$, with nondegenerate extrema for $u<0$ and none for $u>0$. Use parameter $R\sqrt{|u|}$. On larger dyadic annuli of radius $s$ the rescaled level curves have $p/s$ as a regular coordinate and bounded coarea amplitudes. Integration by parts gives $C_N |u|^a(Rs)^{-N}$ per annulus, summable from $s\asymp\sqrt{|u|}$.

Other patches are regular and nonstationary. With two stationary terms in each patch the integrated product remainder is at most $C R^{-3}\int_{R^{-3/4}}^{u_0}u^{2a-3}du=O(R^{-3}\log R)$. After the factor $R^{-2}$ the second product coefficients are bounded by $C |u|^{2a-2}$ and integrable. For the first products, after removing $R^{-1}$, the amplitudes are $O(|u|^{2a-1})$ or smaller, powers of $|u|$ times smooth functions of $\sqrt{|u|}$ on each side. The phase derivative is bounded away from zero or diverges as $|u|^{-1/2}$. The amplitude divided by the derivative vanishes at level 8 with integrable derivative. Thus the off-diagonal first products again give $o(R^{-2})$, including the moving lower cutoff. The omitted part of the diagonal coefficient tends to zero.

**The acoustic end.** At $\nu=0$ the contours scale with $\nu$ and the coarea amplitude including $b$ is $O(\nu^2)$. The integral below $1/R$ costs $O(R^{-5})$. Above it the stationary parameter is $R\nu$ with uniform curvature after scaling. The two-term product remainder is bounded by $C R^{-3}\int_0^{\nu_0}\nu\,d\nu$. The first off-diagonal amplitude vanishes cubically and the phase derivative stays nonzero. This completes the proof that
$$
 \mathcal B P=-U A_a/R^2+o(R^{-2}).
$$

## Passing to the measured cosine

The same bounds without the packet give $P_{R,z}=O(R^{-1})$ and make $R\int|\rho_{R,z}|^2\,d\nu$ uniformly small in the limit on shrinking endpoint neighbourhoods. At the top use the single-contour bound $C\min(1,(Rr)^{-1/2})$ with measure $O(r\,dr)$. At level 8 and zero use the preceding estimates. Cauchy–Schwarz therefore controls the contribution of those neighbourhoods to every sine coefficient. On closed regular intervals the stationary terms have phases $R p_i(\nu)\pm n\nu$. Each $p_i$ is analytic and nonaffine. Excise arbitrarily short intervals around the finitely many zeros of $p_i''$ there. The second derivative bound for oscillatory integrals on the remainder is uniform in $n$. Sending the excised lengths to zero last gives
$$
 \sup_n |(F^a G_n)((R,0)+z)|=o(R^{-1/2}),\qquad
 \sum_n |(F^a G_n)((R,0)+z)|^4=o(R^{-2}).
$$
There are only finitely many offsets. Thus in the [exact cosine comparison](../ASYMPTOTICS.md#what-is-summed) the quadratic term suffices even after differencing and summing over all lags. Its coefficient is $S^2 M_2 J_2\gamma^2/(2\kappa^2)$. Multiplication by the marker factor $-h C/(D^2 N)$ proves the displayed result.

This is a finite kernel identity followed by a plane and large-range asymptotic argument. It fixes a coefficient for the particular shape, exposure, clock and receiver. It also gives the limit of the linear coefficient in an independent [finite booking probability](Rate.lean) at A, taking the derivative at zero before extending the window. A uniformly drawn lag among the first $T$ divides the finite sum by $T$, and its limit at fixed range is zero. A freely recurring emission rate, a common acceleration calibration, other bearings and a conversion of total source energy to gravitational strength remain separate physical questions.
