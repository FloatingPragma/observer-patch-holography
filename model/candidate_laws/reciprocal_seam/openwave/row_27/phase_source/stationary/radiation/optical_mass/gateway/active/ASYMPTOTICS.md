# How the lag window changes the motion of an active marker

**The early fluence has a rigorous sign.** In the horizontal comparison, summing the measured displacements up to $T=\lfloor\tau R\rfloor$ gives an inverse-square scale when $\sqrt6<\tau<\sqrt{56}$. The abrupt last count contributes an oscillation of the same order, too small to reverse the leading sign. One uniformly drawn lag divides the answer by $T$. At growing range that reading scales as **inverse cube**. At fixed 352 counts there is a finite causal cutoff.

There is also a failure of a different proposed limit. Including **all** ages of this one-face launch on the infinite chart gives an unbounded $R^2$-scaled displacement along a subsequence on a lattice axis. The order of limits matters.

[Two exits and work](NOTE.md) · [Gate mixtures](mixed/response.py) · [Recorded windows](mixed/readings.json) · [Clock and marker](../read.py) · [Smooth disk comparison](../../../NOTE.md#why-the-age-sum-falls-as-inverse-radius)

## What is summed

Use the same one operation at A, one at B and free marker translation. Compare red minus blue at A. Positive horizontal displacement is away from A. Write $D=3$ for the number of gateways, $N=121$ for the number of addresses of the fixed real packet $\psi$, $h=1/3$, $\kappa=18$, $S=\sin h$, $C=\cos h$. For independent draws of the same finite ticket law put
$$
 w_j=4j,\qquad p_j=\Pr(+j)+\Pr(-j),\qquad d_j=\Pr(+j)-\Pr(-j),
 \qquad M_2=\sum_j d_j w_j^2,\qquad J_2=\sum_j p_j w_j^2 V^{w_j^2}.
$$
$V$ is the blank one-unit visibility. The exchanged field work difference per sender draw is $-3hS M_2/(\kappa D)$. In particular positive excess work has $M_2<0$.

At offset $z$ from B write $x_z$ for the Cartesian horizontal component in face pitches and $P=(R,0)+z$. For lag $n$ the change of the imaginary part of the directly addressed second hand is exactly
$$
 L_n(P)=S^2\sum_{i,j}d_i p_j V^{w_j^2}e^{-w_j^2 v(P)/(2\kappa^2)}
 [1-\cos(w_i w_j G_n(P)/\kappa)] .
$$
Here $v$ is zero on blank or the excess standing variance, $G_n$ the unit-circulation magnetic response. This is the two-exit identity of the active comparison. The imaginary impulse read by the marker is $-C L_n$. Define the finite difference
$$
 {\cal B}f=\sum_{z,e} e_x\,\psi_z\psi_{z+e}
       [f((R,0)+z+e)-f((R,0)+z)],\quad
 U=\sum_{z,e} e_x^2\,\psi_z\psi_{z+e}>0 ,
$$
where $e$ runs over three undirected bonds once and $e_x$ is its horizontal component. Extend the launch amplitude by zero outside its support. The one-lag mean displacement with gateway and address draws included is
$$
 X_n=-\frac{h C}{D^2 N}{\cal B}L_n .
$$
The infinite translation band has exactly the bond-current first moment used here, since its velocity commutes with its translation generator. One can equivalently take expanding tori before the range limit. At fixed exposure the series for translation has a factorial tail outside the reachable distance at each polynomial order.

For a finite window, first keep all observation cones inside the source preparation and outside periodic images. For the standing variant use the [refined standing quadratures](../../beam/LIMIT.md#what-the-two-count-readings-converge-to) with errors $o(R^{-1})$ on the packet. Then $v(P)=D_0/R+o(R^{-1})$ uniformly over its fixed offsets. This is enough because the common attenuation cancels from the leading difference. The blank needs no standing limit. The all-age statement below takes the plane limit **before** removing the age cutoff. No assertion is made about an infinite wait on a finite torus.

## Horizontal window theorem

Use reciprocal coordinates $p=k_1,\ \eta=k_2-p/2$ dual to $(i+j/2,j)$ at axial site $(i,j)$. Put
$$
 \lambda=6-2\cos p-4\cos(p/2)\cos\eta,\quad
 \omega=2\arcsin(\sqrt\lambda/6),\quad
 b=h\lambda/\sin\omega.
$$
Then $G_n(P)$ is minus the inverse spatial Fourier coefficient of $b\sin(n\omega)$, with measure $dp\,d\eta/(2\pi)^2$. In the following functions take $\eta=0$, $0<p<\pi$, $z_0=\cos(p/2)$:
$$
 v_g=\omega_p,\qquad
 v_g^2=\frac{(1+z_0)(1+2z_0)^2}{4(2+z_0)(7+z_0+z_0^2)},\qquad
 d=\omega_{\eta\eta}=\frac{2h^2 z_0}{\sin\omega}.
$$
The displayed speed decreases strictly from $1/\sqrt6$ to $1/\sqrt{56}$ by differentiation. For $\sqrt6<t<\sqrt{56}$ let $p_t$ solve $t v_g(p_t)=1$, and put
$$
 B(t)=\frac{b(p_t)^2}{8\pi^2 t^2[-v_g'(p_t)]d(p_t)},\qquad
 I(t)=\int_0^{p_t}\frac{b(p)^2}{8\pi^2d(p)}\,dp
     =\int_{\sqrt6}^{t}B(u)\,du,\qquad
 Q=\frac{h C S^2 M_2 J_2}{2\kappa^2D^2N}.
$$

**Smooth window.** Let $W$ be smooth with compact support in $(0,\sqrt{56})$. Then
$$
 R^2\sum_n W(n/R)X_n
 \longrightarrow Q U \int_{\sqrt6}^{\sqrt{56}} B(t)[W(t)-tW'(t)]\,dt .
$$
In particular a nonnegative window with nonincreasing weight from the first front onwards, positive on some open part of that interval, gives the sign of $M_2$. Any earlier smooth rise may be put before the first front. This comparison is a weighted sum, or a slope per unit activation probability assigned to each lag. A single draw proportional to $W$ has the additional divisor $\sum_n W(n/R)$.

**Hard window.** Write $t=T/R$ within a fixed compact subinterval of $(\sqrt6,\sqrt{56})$, $p=p_t$, $\omega=\omega(p,0)$, and
$$
 J(p)=\sum_{z,e}e_x\psi_z\psi_{z+e}
       [e^{-2ip x_{z+e}}-e^{-2ip x_z}] .
$$
Then
$$
 \boxed{
 R^2\sum_{n=1}^T X_n
 =Q\left\{U[I(t)+t B(t)]
    +B(t)\Re\frac{e^{2i(T\omega-Rp)}J(p)}{1-e^{-2i\omega}}\right\}+o(1).
 }
$$
Here $|J|\le 2pU$. The last term in braces has magnitude at most $B p U/\sin\omega < B t U$. Indeed $p v_g<\sin\omega$ is equivalent to
$2\lambda-p\lambda_p>\lambda^2/18$. Write $\lambda=\sum_{j=1}^3 l_j$ with $l_j=4\sin^2 x_j$ and $x_j=p/2,p/4,p/4$. For $0<x\le\pi/2$, $1-x\cot x\ge x^2/3$, by differentiating $(1-x^2/3)\sin x-x\cos x$. Thus
$$
 2\lambda-p\lambda_p
 =2\sum l_j(1-x_j\cot x_j)
 \ge \tfrac23\sum l_j x_j^2
 >\tfrac16\sum l_j^2\ge\lambda^2/18 .
$$
The sign follows without phase averaging. If $M_2=0$, the stated leading term vanishes and there is no conclusion about a subleading sign.

## Why differencing the fluence is legitimate

For $t=n/R<\sqrt{56}$ the stationary points of the positive-frequency integral with phase $n\omega-k\cdot P$ near the positive horizontal ray are confined to the low branch. At a horizontal stationary point $\omega_\eta=0$ requires $\eta=0,\pi$ or $|p|=\pi$. The last two alternatives have $\lambda\ge8$, $|\lambda_p|\le2$, so $|\omega_p|\le1/\sqrt{56}$. On closed time intervals below this threshold, unwanted high frequencies give arbitrarily high inverse powers of $R$ by parts. Use a smooth spectral cutoff below 8, equal to one through all contributing low frequencies. This argument holds for bounded spatial offsets.

For a smooth time window it is important also to control the first front at $t=\sqrt6$. Write the positive-frequency integral as $\int e^{in\omega}\rho_P(\omega)d\omega$, where $\rho_P$ is the inverse coefficient of $b\,\delta(\omega-\omega(k))$ with the cutoff. For $P/R$ close to the horizontal unit vector, one-dimensional stationary phase on each level curve gives two conjugate terms. On the horizontal at $P=(R,0)$ the forward term is
$$
 R^{-1/2}\exp[-iRp+i\pi/4]\,
 \frac{b}{(2\pi)^{3/2}\sqrt{v_g d}},
$$
times the cutoff. Indeed $dp/d\omega=1/v_g$ and the second derivative of $p$ along $\eta$ at fixed frequency is $-d/v_g$. For $P=(sR,0)$ replace $R$ by $sR$ in this expression. The coefficients and normalized phases extend smoothly in $P/R$ near this ray, with zero first transverse derivative of the leading fluence by reflection.

Here are details of the needed accuracy. At $\omega=0$ rescale the contour by $\omega$ before stationary phase. Its amplitude with coarea measure is $O(\omega^2)$, and the large parameter is $R\omega$. For $\omega\ge1/R$ keep the first two terms, with amplitudes $R^{-1/2}O(\omega^{3/2})$ and $R^{-3/2}O(\omega^{1/2})$. The remainder is $O(R^{-5/2}\omega^{-1/2})$. These bounds are uniform by smoothness of the rescaled strictly curved extremal patches and integration by parts elsewhere. Below $1/R$ the unexpanded term is $O(\omega^2)$. The total discarded spectral $L^2$ norm is $O(R^{-5/2}\sqrt{\log R})$, so by Parseval its contribution to the squared sum is $o(R^{-2})$.

In the product of two frequency integrals Poisson summation for $W(n/R)$ localizes the frequency difference to $u/R$, with rapidly decaying weight in $u$. The sum-frequency term of the sine square contributes only near zero and is $O(R^{-5})$ by the same low-frequency bound. No nonzero alias enters. For a phase $-R f(\omega)$ from one extremum, the equal-branch difference expands to first order in $1/R$ after extracting the factor $e^{\pm iu f'}$. The amplitude has the same integrated expansion, since the leading coefficient and its first derivative are $O(\omega^{3/2})$ and $O(\omega^{1/2})$ and its second derivative is integrable. The opposite extrema give a residual phase $\pm2Rf$ with $|f'|$ bounded below. Two integrations by parts in the leading term and one in the correction give $o(R^{-2})$ after the common $1/R$ factor. The cutoff vanishes at the upper end and the leading product vanishes cubically at zero. Equivalently extend the amplitudes by zero and use the integrable second-derivative bound for the leading coefficient. All bounds hold locally uniformly in $P/R$.

The time sum therefore has form $R^{-1}F(P/R)+R^{-2}F_1(P/R)+o(R^{-2})$ with continuous $F_1$. The factor $1/2$ for the sine and $2\pi$ from Fourier inversion select the positive time extremum. On the horizontal
$$
 F(s,0)=\frac1s\int B(t)W(st)\,dt .
$$
This two-term expansion permits the packet difference. Applying $\mathcal B$ gives $U\partial_s F(1,0)/R^2+o(R^{-2})$.

For the sharp endpoint split the window into a smooth part covering the first front and a remainder supported away from it, smooth up to $T$. An early missing prefix before $n<R/2$ is identically silent by finite support for large $R$. On the remaining compact time interval the two-dimensional stationary phase Hessian is nonsingular and has signature zero. The leading squared reading is
$$
 \frac{B(t)}{R^2}
 [1-\cos(2n\omega(p_t)-2Rp_t-2p_t x_z)] .
$$
For the nonoscillatory part use the leading envelope at the displaced position. Its radial dependence is $s^{-2}B(t/s)$ and the transverse derivative vanishes. The integrated radial derivative is $-I(t)-t B(t)$ for the combined window. The next nonoscillatory coefficient and Euler endpoint correction are smooth and independent of bounded offsets at their leading order, so cancel under $\mathcal B$. In the oscillatory part the phase increment is $2\omega(p_t)+O(1/R)$, separated from multiples of $2\pi$. Discrete summation by parts twice gives just the last value divided by $1-e^{-2i\omega}$ up to $O(R^{-1})$ before the common $R^{-2}$ factor. The next oscillatory coefficient is lower order by the same estimate. This yields the displayed boundary term.

Finally the exact cosine response can be used here. Uniformly up to the chosen last time $\sup_n|G_n|=o(R^{-1/2})$. For frequencies below a small fixed $\delta$ the contour bounds give $O(R^{-1/2}\delta^{5/2})+O(R^{-3})$. Away from zero the stationary points relevant to the time range are nondegenerate, giving $O_\delta(R^{-1})$. Send $\delta$ to zero last. Since $\sum G_n^2=O(R^{-1})$ on this window, $\sum G_n^4=o(R^{-2})$. The quadratic term in $L_n$ suffices even for the packet difference.

## A finite check of the endpoint term's scale

Take $T=4R$ and the blank. This uses **all** lags through $4R$, distinct from both the single-lag column at $4R$ and the common 352-count window. For this packet $U=1.4323897911$. At $t=4$, $p_t=2.31855896$, $I=0.33719552$ and $B=0.34255371$. The table gives $10^5R^2\sum_{n=1}^{4R}X_n$. The last two columns use the formula above with the finite blank visibility. The bound is for the displayed oscillation alone. It does not bound the finite-range remainder.

| Tickets | 24 | 40 | 64 | Main term | Oscillation bound |
|---|---:|---:|---:|---:|---:|
| single_+1 | 1.674369 | 1.673468 | 1.672981 | 1.668164 | 0.000083 |
| pair_3 | −3.625934 | −3.626817 | −3.626679 | −3.616809 | 0.000180 |
| same_work | −3.626857 | −3.627135 | −3.626802 | −3.616809 | 0.000180 |
| pair_4 | −6.286386 | −6.288386 | −6.288297 | −6.271277 | 0.000312 |

The equal-work pair here shares both $M_2$ and $J_2$, so it shares this leading motion even though its [beam turn can reverse](mixed/NOTE.md). At $R=64,T=352$ the single-lap positive reading in the same units is 3.848455, with main prediction 4.065860. At $R=48,T=352$ the two numbers are 8.359508 and 50.716305. The latter window approaches the flat part of the spectrum and is a poor numerical approximation. No uniform error near $\sqrt{56}$ is implied.

Reproduce the finite columns from the RER root with the Collider alongside it.

~~~sh
PYTHONPATH="$PWD/../large-defect-collider:$PWD" python3 -B - <<'PY'
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.mixed import response as m
x, psi = m.a.gate.packet()
r = np.array([24, 40, 64])
g = m.a.green(x[None] + np.column_stack((r, 0*r))[:, None, :])
weights = m.centre_weights(x, psi)
for name in ('single_+1', 'pair_3', 'same_work', 'pair_4'):
    y = m.change(g, 0, m.PROGRAMS[name])[0]
    dx = (y @ weights)/(m.CHOICES**2 * len(x))
    print(name, [round(1e5 * R**2 * dx[1:4*R+1, j].sum(), 6)
                 for j, R in enumerate(r)])
PY
~~~

## What happens away from the horizontal

The proof applies unchanged on all six symmetry axes. A general bearing changes the speed and curvature on the relevant level curve. There is a common short interval just above $\sqrt6$ where every direction has the same **radial sign**. To see this, use physical reciprocal coordinates $k$ and the three unit axes $e$. Cauchy and $\sum ee^\top=(3/2)I$ give
$$
 |\nabla\lambda|^2\le6\sum_e\sin^2(k\cdot e)\le6\lambda(1-\lambda/12),
 \quad
 |\nabla\omega|^2\le\frac16\,\frac{1-\lambda/12}{1-\lambda/36}.
$$
Thus only small $k$ can contribute just above first arrival. Uniformly in angle,
$\omega=c|k|(1-7|k|^2/288+O(|k|^4))$, $c=1/\sqrt6$. Each small level curve is strictly convex. Along the branch of fixed outward normal the speed decreases strictly from $c$ and $|k||\nabla\omega|<\sin\omega$ for small nonzero $k$, with leading gap $c|k|^3/48$.

The same contour argument uses the projected stationary phase $k\cdot P$ and the corresponding directional density. In the radial derivative, dilation at fixed normal gives the same $s^{-2}B(t/s)$ envelope with $B$ now direction dependent. The packet's tensor $\sum ee^\top\psi_z\psi_{z+e}=U I$ by sixfold symmetry. For a unit radial vector $n$, the terminal displacement factor in that direction is bounded by $2\sum |e\cdot n||k\cdot e|\psi_z\psi_{z+e}\le2U|k|$. The strict sign estimate follows as before. A transverse component and directional variation of strength remain possible. This local extension does not assert a common last time $\sqrt{56}$ off the axes.

## Why an unrestricted age sum fails

Take the infinite plane first, then sum with weights $e^{-\epsilon n}$ and send $\epsilon\downarrow0$ at fixed observation point. The same limit is obtained by increasing a hard cutoff there. With the full coarea density, which is real by inversion symmetry, sine Parseval gives
$$
 P_\infty(X)=\sum_{n=1}^{\infty}G_n(X)^2
   =\frac\pi2\int_0^\pi \rho_X(\omega)^2\,d\omega .
$$
The density vanishes outside the band. Its absolute value is bounded by the density at the origin, square integrable because the isolated saddles of the triangular symbol are Morse with logarithmic density singularities. This also follows directly from the displayed dispersion. At level 8 the critical points have Hessian determinant $-4$ in $(p,\eta)$, the upper maxima are nondegenerate and the low-frequency density is $O(\omega^2)$. At almost every frequency the oscillatory contour integral tends to zero along the horizontal, since the horizontal projection on each analytic arc is nonconstant except at the flat level. Consequently $P_\infty((R,0)+z)\to0$ by domination.

In the opposite direction take any fixed band with $0<p_0<p<p_1<\pi$ on the forward branch. Its contribution to $R P_\infty$ tends to
$$
 \frac1{8\pi^2}\int_{p_0}^{p_1}\frac{b^2}{d}\,dp .
$$
The two extrema give this constant after the doubled phase averages out. All other frequencies contribute nonnegatively. As $p_1\uparrow\pi$ this lower bound diverges logarithmically because $d$ vanishes linearly while $b$ stays nonzero. Thus $R P_\infty\to+\infty$ at every fixed packet offset. This argument needs no exchange of a nonuniform asymptotic expansion with the endpoint integral.

For $M_2\ne0$ the signed sum $Y=\operatorname{sign}(M_2)\sum_{n\ge1}L_n$ is asymptotic to the positive multiple $S^2|M_2|J_2P_\infty/(2\kappa^2)$ since $\sup_n |G_n|^2\le P_\infty\to0$. To see why the result survives the packet difference, write $\mathcal B$ as a sum over offsets of weights
$$
 q_z=\psi_z\sum_e e_x(\psi_{z-e}-\psi_{z+e}).
$$
Mirror offsets have opposite weights. Those at horizontal offset $x>0$ have nonnegative weight because the launch is radially decreasing. Choose the three positive-horizontal bond directions and pair the two oblique neighbours at each common height. Some weights are strictly positive. Thus $\mathcal B Y$ is a positive combination of differences $Y(R+x,y)-Y(R-x,y)$. Summing each difference over integer centres from $R$ to infinity telescopes to minus the first $2x$ samples, since $2x$ is integral and $Y$ tends to zero. The magnitude of this tail times $R$ tends to infinity. If the individual displacements were $O(R^{-2})$, their tail times $R$ would be bounded. Hence the all-age displacement has **no finite inverse-square bound** along this axis. The conclusion concerns the sum. Averaging one draw over all ages first gives zero at fixed $R$.

## A concrete change of the emitter

A coherent circulation pattern of weight two at A and one at each of its six neighbours has Fourier multiplier $2+2\sum_e\cos(k\cdot e)=8-\lambda$. For the corresponding signed pair of whole-pattern displacements the preceding squared spectral integrand gains $(8-\lambda)^2$. Near $p=\pi$ the new integrand vanishes linearly instead of diverging. **This removes the specific logarithmic lower bound.** A lottery over the seven locations squares the individual responses before adding and does not give this zero.

Implementing that change needs both outcomes of a single conditional loop word to realize the whole pattern coherently, with spectator and charge restoration and a new work calibration. The squared gradient of the stream is 24 instead of 6 by counting the twelve internal edges, so the quadratic launch cost at the same charge is four times as large. A shared sender and receiver design would also need the receiver form factor and visibility recomputed. The zero alone gives no full-band upper estimate for the spatial difference, no cancellation proof for interference between different extrema above level 8, no rotational invariance and no stationary source. The point-launch test would remain a separate comparison.

All conclusions here are for displacements after triggered encounters. They do not identify repeated free acceleration, the inertial mass of an assembled source, a persistent Newton coupling or a common geometry for all markers.
