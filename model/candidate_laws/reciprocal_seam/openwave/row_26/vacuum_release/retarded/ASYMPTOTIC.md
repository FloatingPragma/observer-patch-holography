# From retarded exchange to an inverse-square release response

A source exchanges at a weak constant rate after a smooth start. A receiver lets the field reach it, releases a packet and records the displacement. **The derivative of the initial acceleration with respect to the source rate has an inward inverse-square term.** Its coefficient follows from a measured source work contrast, a two-hop visibility and the field calibration. The sign, normalization and domain of this statement matter. The term comes from a signal at the retarded time. Interpreting it as a persistent acceleration of a gravitating mass requires more evidence.

This is an analytic limit of the [registered chart and field construction](../../../../SPEC.md#declared-construction). No new archive is sampled here. The proof uses the [dressed release](../README.md#predicting-a-displacement-from-two-paths), the [electric pilot and longitudinal phase](../composite/field_release/README.md#the-retarded-comparison), and the [finite sphere heat kernel estimates](../mesh_limit/LIMIT.md). The [continuum check](continuum/NOTE.md) uses the conjugate convention for the complex kernel. Here a positive frequency enters as $e^{+in\theta}$.

## The measured comparison

Use a regular patch of the fully enrolled chart. Give its dual triangular lattice unit face pitch. Denote the area of a fundamental parallelogram by $A$, and put

$$
 A=\sqrt3/2,\quad \gamma=3/2,\quad c=\sqrt\gamma/3,\quad
 \kappa=18,\qquad K=\frac{A}{4\pi\kappa\gamma^{3/2}} .
$$

The source and receiver are centred on two hexagons separated by $RN$ with $|N|=1$. Write $N^\perp$ for $N$ rotated through a right angle. The six owners around each centre are indexed cyclically. With $b_j$ the six unit directions to adjacent faces, the owner between directions $j$ and $j+1$ has position $v_j=(b_j+b_{j+1})/3$ relative to its centre.

* In a background of upper singles use one source seam on the first hexagon, with a colour and a lower in the two possible orders ($q=4$). Place the two other compensating colours in a pair related by central inversion about the seam midpoint. For edge $v_{e-1},v_e$ one may take $v_{e+1}$ and $b_e-v_{e+1}$, or $v_{e-2}$ and $b_e-v_{e-2}$, and average the two placements on fresh copies. Compare the equal real sum and difference of the orders. Park the other stocks. Repeat for the six choices of source edge on fresh copies and take their **mean**, with no coupling of the edge choice to the probe. This is an average of separately prepared sources.
* At the receiver prepare a lower ($|p|=3$) uniformly on one triple of alternating corners. Use the equal incoherent mixture of the two coherent triples, each with positive amplitudes. Park three compensating colours in a threefold orbit outside the two-hop probe neighbourhood, for example at $v_i+3b_i$ for $i=0,2,4$. Give each joint choice of material words its own minimum electric field and the c5 transverse vacuum. No initial tag location is read out. Each group is compact and neutral.
* Count local field comparisons from preparation. The declared c3 rule pairs these indices. Use the common source rate schedule below. Release the probe at record $T$. The source contact alone operates in this interval. Fields advance freely between appointments. The exposure per active comparison at the plateau is $\epsilon$ in unit-gap hand units.
* Open all probe contacts together at release, with the field step parked for the [initial acceleration comparison](../cone/README.md#first-response-from-the-shared-electric-records). Record the mean tag position over **all** endpoints. Around the tag the diagonal material cost is constant. Within a triple no adjacent pair can interfere, so the initial velocity vanishes after any field wait and any source history. The two-hop corner interference survives with exactly the same weight as for the coherent six-site launch.
* Measure the higher minus lower opening work $\Delta E_A$ by the odd probability difference at the source. Load, sharp probabilities and support costs agree. If $x_A$ is twice the real coherence times the one-hop vacuum visibility, then $\Delta E_A=-\Delta x_A/2=F_A$ for the opposite signs. Use the mean gap over the six settings on a finite sphere. Let $F_2$ be the probe's flat two-hop overlap including $p$, from the independently calibrated difference of its paths.
* Write $\Delta\ddot X(\epsilon)$ for the difference of mean initial probe accelerations in face pitches per squared probe exposure. Take the derivative at $\epsilon=0$ **before** the distance limit. The result is

$$
 \boxed{\displaystyle
 \left.\partial_\epsilon\Delta\ddot X\right|_0
 =
 -\Delta E_A F_2 q^2p^2\frac{\pi K^2}{128c}\frac{N}{R^2}
 +o(R^{-2}).}
$$

### One schedule for every receiver

In the [regular-chart calculation](release/mesh.py) choose a band $B\le R\le 2B$ before comparing the probes. For $0<x<1$ define $f(x)=1/(1+\exp(1/x-1/(1-x)))$. Extend smoothly by zero at and below zero and by one at and above one. At record $s$ apply source exposure $a_s=\epsilon f(cs/(2B))$. Hold the rate constant after $2B/c$ and choose a common integer $T$ with $4.25\le cT/B\le C$ for some fixed $C$. No receiver's individual distance enters the schedule.

For the proof let $n=T-s$. By causality in section 1 the response is exactly zero when $n<R/2$ for sufficiently large $R$. The pilot advances at most one face neighbourhood per comparison and the nearest relevant faces are at least $R-O(1)$ pitches apart. Thus insert a smooth cutoff $g(n/R)$ equal to zero through $1/4$ and one from $1/2$ onward. Equivalently use $a_s=\epsilon\phi(cn/R)$ for the derivative, where
$$
 \phi(t)=g(t/c)\,f((cT-Rt)/(2B)).
$$
The functions have common compact support in positive times, uniform derivative bounds, and all equal one near $t=1$. The upper edge of the radial band has a margin of at least $0.25B$ at the retarded time. The derivative sums the effects of the slots by the product rule. No division by the number of slots occurs. A single impulse or a fixed total exposure spread over an increasing number of records is a different test.

## 1. Reduce the two local records to a causal kernel

Take oriented source and probe writes $u,v$ of unit charge. A write can be a signed path. In the [mode normalization](../README.md#predicting-a-displacement-from-two-paths) let $d_u$ be the real transverse displacement per unit write. Thus $d_u$ is the signed face difference in mode $j$ divided by $\sqrt{2\kappa\lambda_j\Omega_j}$, with $\Omega_j=\sqrt{\lambda_j(1-\lambda_j/36)}$. Let $P_L$ project onto the gradient electric fields and write $L_{uv}=u^\top P_L v$. Define

$$
 C_{uv}(n)=\sum_j d_{uj}d_{vj}e^{in\theta_j},\quad
 H_{uv}(n)=C_{uv}(n)+inL_{uv}/(6\kappa),\qquad
 \theta_j=2\arcsin(\sqrt{\lambda_j}/6).
$$

The imaginary part of $H$ is the sum of received electric pilot values for the preceding $n$ steps divided by $6\kappa$. It vanishes before a signal arrives. In particular a nonzero equal-slot vacuum correlation does not produce an early response.

For one source pair and one probe pair label alternatives by $\sigma,\tau=\pm1$. Choose signs so moving from minus to plus writes $qu$ or $pv$. The four minimum field phases per step are

$$
 V_{\sigma\tau}=V_0+u_0\sigma+v_0\tau+J\sigma\tau,\qquad
 J=qp L_{uv}/(12\kappa).
$$

Indeed the squared minimum divided by $6\kappa$ is the phase, and the two minimum differences are $qP_Lu,pP_Lv$. For the two-hop probe comparison the charge difference is the endpoint difference and $v$ is the entire signed two-hop write. In the regular limit $u_0=O(R^{-2})$ and $v_0=O(R^{-3})$ for these preparations, as shown below. Both may depend on the probe pair and the source seam.

Write $S_u$ for the dressed swap and $S_v$ for the two-way comparison of the two paths (on their endpoint space). Put $P_u=(1-S_u)/2$ and $P_v=(1-S_v)/2$ on the two pairs. For a single insertion at $s$ and a readout at $T$ put $n=T-s$. At zero source rate,

$$
 i\langle[P_u(s),P_v(T)]\rangle=2\operatorname{Im}\langle P_v(T)P_u(s)\rangle.
$$

Only the crossed swap product contributes. In $\langle S_v(T) S_u(s)\rangle$ the intermediate word is $(-\sigma,\tau)$ and the final word is $(-\sigma,-\tau)$. The longitudinal factor is $\exp[-i\alpha\sigma-i\beta\tau+2inJ\sigma\tau]$ where $\alpha=2su_0,\ \beta=2Tv_0$. The phase of the interaction between the two charge differences depends only on the lag since its two contributions have opposite signs. The displacement overlap gives the product of the two one-path visibilities times $\exp[-\sigma\tau qp\overline{C_{uv}(n)}]$. Summing the four real-coherence contributions therefore gives

$$
 \partial_{a_s}\langle P_v(T)\rangle\big|_0
 =-\frac{x_A x_v}{2}\,\mathcal R_{uv}(n),\qquad
 \mathcal R_{uv}(n)=
 \operatorname{Im}\left[
 \cos\alpha\cos\beta\cosh(qpH_{uv}(n))+
 \sin\alpha\sin\beta\sinh(qpH_{uv}(n))\right].
$$

Here the probe pair is normalized to equal positive amplitudes on those two words, so $x_v=F_2$ for the path pair. The variable $a_s$ is the exposure at just this appointment. The sign of the mixed term follows because the average of $\sigma\tau e^{-i\alpha\sigma-i\beta\tau}$ is $-\sin\alpha\sin\beta$. At $s=0$ the first phase drops out. This derivation uses real product amplitudes, with the minimum fields prepared on each joint word. A different prehistory of the radiation, or an unknown wait before the first operation, requires another calculation.

For the six-site probe the acceleration from a given corner is $v_j/12$ times its real path visibility, by the two-hop double commutator. The factor includes the opening pair weight $2/6$. Its visibility derivative is $-2$ times the normalized odd derivative above. For corner $j$ the probe write is the sum of the two face differences from the central face to its neighbours in directions $b_j,b_{j+1}$, up to one common sign. Thus for each source contact and corner the signed contribution to the acceleration derivative is

$$
 -\frac{v_j}{6}\Delta E_A F_2\mathcal R_{uv}(n).
$$

The same algebra applies to a finite linear combination of signed unit writes in $H$. A physical visibility with such a write still requires its own preparation and path identification.

## 2. Uniform bound on the regular lattice

Let $a_1,a_2,a_3$ be the three unoriented unit directions of the triangular lattice. The symbols, using $k$ in developed Cartesian coordinates, are

$$
 w=\sum_i 4\sin^2(k\cdot a_i/2),\quad
 \Omega=\sqrt{w(1-w/36)},\quad
 \theta=2\arcsin(\sqrt w/6).
$$

For unit dual bond directions $a,b$ let $r$ be the vector between their midpoints, $r=RN+\delta$ with a bounded offset. The transverse kernel for this pair is the integral on a reciprocal cell of

$$
 \frac{A}{(2\pi)^2}e^{ik\cdot r+in\theta}
 \frac{4\sin(k\cdot a/2)\sin(k\cdot b/2)}{2\kappa w\Omega}\,d^2k.
$$

The midpoint convention absorbs the phases of the two differences. The product with its spatial exponential is periodic. For $\rho=|k|$ the sums of squared and fourth powers of the directional cosines are $3/2$ and $9/8$. Hence $w=\gamma\rho^2-3\rho^4/32+O(\rho^6)$ and $\theta=c\rho(1-7\rho^2/288+O(\rho^4))$. The multiplier after the exponential is $O(\rho^{-1})$.

Uniformly on the time window, $C=O(R^{-1/2})$. Near zero, integrate in the angle first. The phase divided by $R\rho$ has angular part $N\cdot\widehat k+O(R^{-1}+\rho^2)$ in any fixed differentiability norm, up to an angle-independent term. The radial measure cancels the multiplier singularity. The two stationary directions are nondegenerate, so the angular bound is $O(\min(1,(R\rho)^{-1/2}))$ by the second derivative estimate near them and integration by parts elsewhere. Integrate in $\rho$.

Away from the origin the Hessian of $\theta$ has at least one nonzero entry at every point. To check this use coordinates $s=k_x/2$, $z=\sqrt3\,k_y/2$, $a_*=\cos s$, $b_*=\cos z$. Then $w=4(2-a_*^2-a_* b_*)$. A zero Hessian would require $\nabla^2 w=B\nabla w\otimes\nabla w$ with $B=(1-w/18)/(2w(1-w/36))>0$. If both sines are nonzero, the mixed entry gives $-1=4B a_*(2a_*+b_*)$. In particular $a_*\ne0$. The $zz$ entry gives $b_*=4B a_*\sin^2z$, a contradiction in signs. If $\sin s=0$, $w_s=0$ and $w_{ss}=4(2+a_* b_*)>0$. If $\sin z=0$, $w_z=0$ and $w_{zz}=4a_* b_*$ would require $a_*=0$, in which case $w_{ss}=-8$. This exhausts the cases. On a finite smooth partition choose one direction in each patch with second derivative bounded away from zero. The linear spatial phase drops from that derivative. The one-dimensional van der Corput bound in that direction gives $O(n^{-1/2})$ uniformly, and $n$ is comparable with $R$ on the window.

For disjoint seams $P_L$ is the negative of the transverse projector there. Its Fourier multiplier is the negative of the product of the two differences divided by $w$. For $\nu=r/|r|$ write $l=(a\cdot\nu)(b\cdot\nu)$ and $m=(a\cdot\nu^\perp)(b\cdot\nu^\perp)$. Then

$$
 L_{uv}=\frac{A(l-m)}{2\pi\gamma |r|^2}+o(R^{-3}).
$$

Indeed subtract the leading symbol $-(a\cdot k)(b\cdot k)/(\gamma |k|^2)$ with a smooth cutoff equal to one near zero. The remainder has derivatives of order $j\le3$ bounded near zero by $O(\rho^{2-j})$. Its weak third derivatives are integrable, hence its coefficient is $o(R^{-3})$. For a half-lattice midpoint offset one can absorb the fixed half-offset into the amplitude before integrating by parts on the torus. The leading transform is obtained by two derivatives of $-\log|r|/(2\pi)$. Cutting off the high frequencies changes it by a rapidly decreasing function away from zero, by integration by parts to any order greater than two. This also shows the longitudinal part of $H$ is $O(R^{-1})$ on the window.

## 3. Why a smooth finite window keeps the continuum coefficient

First check the detunings. Under central inversion the two isolated source energies agree. The same holds for the two isolated probe positions in a corner by a $120^\circ$ rotation. Any compact neutral charge vector is the divergence of a bounded local sum of unit writes, for example by connecting its charges along paths. Cross energies are then contractions of those writes with $P_L$. Their $O(R^{-2})$ leading term involves only the vector sums of the oriented dual writes at each end by section 2. The sum is proportional to the charge dipole rotated through a right angle, since each dual crossing is the same signed right-angle rotation and scaling of the corresponding owner link. The common factor is immaterial here. Hence all cross energies are $O(R^{-2})$, and the cross energy of the **mean** source with the probe difference is $O(R^{-3})$ because that source has zero dipole by inversion. This proves the bounds on $u_0,v_0$.

The mixed sine term of $\mathcal R$ has sum bounded by $O(R\cdot R^{-1}R^{-2}R^{-1/2})=O(R^{-5/2})$. For the other term write $\psi(t)=\phi(t)\cos(2(T-Rt/c)u_0)\cos(2Tv_0)$. This is a uniformly smooth family with fixed compact support, and $\psi-\phi=O(R^{-2})$ in each fixed differentiability norm. The sum of the order-eight and higher terms of $\cosh(qpH)$ is $O(R^{-3})$ by section 2. Keep the powers two, four and six. They involve **positive-frequency sums**, since they are powers of $H$ itself. Replacing them by absolute squares would introduce frequency differences and change the result.

A term with $h$ transverse factors and $j$ longitudinal factors has $n^j$ times $h$ spectral integrals. With $\widehat f(\xi)=\int f(t)e^{i\xi t}\,dt$, Poisson summation gives the time sum as

$$
 (R/c)^{j+1}\sum_{m\in\mathbb Z}
 \widehat{t^j\psi}\left((R/c)(\theta_1+\cdots+\theta_h-2\pi m)\right).
$$

For $m=0$ rapid decay localizes every variable to the origin. Each transverse factor costs $O(R^{-1})$ by scaling $k=z/R$ and using the integrable majorant
$\prod_i |z_i|^{-1}(1+\sum_i |z_i|)^{-J}$ for sufficiently large $J$. Each longitudinal factor with its power of $n$ costs $O(R^{-1})$. The total is $O(R^{1-h-j})$. Since $\theta\le\pi/3$, nonzero aliases decay to arbitrary order except possibly $h=6,m=1$. Then all six angles must approach their maxima. The maxima of $w=9$ are isolated and nondegenerate, as follows from $9-w=(2a_*+b_*)^2+1-b_*^2$. Near them the amplitudes are bounded. Scaling all twelve coordinates by $R^{-1/2}$ gives $O(R^{-6})$ before the outer time factor, hence $O(R^{-5})$ in total.

Thus only the quadratic term contributes through $R^{-2}$. In its zero alias replace $\psi$ by $\phi$ with error $o(R^{-2})$. Replace $\theta$ by $c\rho$ and the transverse multiplier by its homogeneous leading part. The errors are $O(R^{-3})$ after summing. Indeed at $z/R$ the relative scale of the multiplier correction is $O(|z|^2/R^2)$ in the bound by $1/|z|$, and the scaled frequency error is $O(|z|^3/R^2)$. The Schwartz majorant absorbs either polynomial, including in a mean-value estimate for the transformed window. Replacing the longitudinal projector by its leading term costs $o(R^{-2})$. Retain the spatial phases at the **actual midpoints**. Expanding one such phase to first order in $\delta/R$ is justified by the same majorant with two extra powers of $|z|$. All these bounds apply to mixed products of two different translated kernels.

## 4. First differences of the front

The Poisson calculation converts the quadratic time sum into a continuum integral through error $o(R^{-2})$. The continuum multiplier is $(a\cdot k)(b\cdot k)/(2\kappa\gamma^{3/2}|k|^3)$. Give each transverse factor an Abel regulator $e^{-\epsilon R|k|}$, then let $\epsilon\downarrow0$. The transformed-window bounds in section 3 justify this operation even with a first spatial derivative. For $\rho_r=|r|$, put $t_r=cn/\rho_r$, $z=\epsilon R/\rho_r-it_r$ and $f=\sqrt{1+z^2}$ with positive real part. Radial integration followed by the [elementary angular integral](continuum/NOTE.md#unit-writes-at-two-places) gives the continuum transverse expression
$K[(m-l)(f-z)+l/f]/\rho_r$. Since $Kc=A/(12\pi\kappa\gamma)$, restoring the longitudinal phase cancels the term linear in $t_r$. Thus the effective factor inside the integral is

$$
 H^{\mathrm{cont}}=\frac{K}{\rho_r}
 \left[\frac l f+(m-l)f\right],\qquad
 f=\sqrt{1-(t_r+i0)^2}.
$$

The equality uses boundary values under the integral. The omitted regulator term is proportional to $\epsilon R/\rho_r$ times a smooth factor. Its products with the remaining factors and their first derivatives vanish in the limit, since these boundary values exist as distributions. Equivalently one may add the same small imaginary time to the linear longitudinal term before taking the limit. Every factor then uses the same complex time. Products mean limits from that side, **never** products of independently evaluated real-axis singularities.

For two displaced kernels define $l_i=(a_i\cdot N)(b_i\cdot N)$ and $m_i=(a_i\cdot N^\perp)(b_i\cdot N^\perp)$ with $a_i,b_i$ now the two bond directions of pair $i$. Set $l'_i=(a_i\cdot N^\perp)(b_i\cdot N)+(a_i\cdot N)(b_i\cdot N^\perp)$. Let $I_{12}$ be the sum of $\phi(cn/R)\operatorname{Im}(H_1 H_2)$ with the separation vectors $RN+\delta_i$. Write $d_i=\delta_i\cdot N$ and $e_i=\delta_i\cdot N^\perp$. For clarity allow $\phi(1)=1$ and $\phi'(1)=w_1$ here. Then

$$
 I_{12}=\frac{\pi K^2}{2cR}\left[
 l_1 l_2-\frac{B_{12}+B_{21}}{R}\right]+o(R^{-2}),
\qquad
 B_{ij}=d_i\left(\frac{1-w_1}{2}l_i l_j+l_i m_j-m_i l_j\right)
              -e_i l'_i l_j.
$$

To see the signs put $t=cn/R$ at zero offsets. The only imaginary contribution to the product comes from the pole $f^{-2}$. On positive times
$\operatorname{Im} f^{-2}=\pi\delta(1-t^2)$ and
$\operatorname{Im} f^{-4}=-\pi\delta'(1-t^2)$.
These follow from the imaginary part of $1/(x-i0)$ and its derivative, or the Lorentzian regulator. Their integrals against $\phi$ are $\pi/2$ and $\pi(1-w_1)/4$ by changing variables to $1-t^2$. In the radial derivative of the first factor at fixed time, after removing $-K/R^2$, one gets

$$
 l_i/f^3+(m_i-l_i)(1-2t^2)/f .
$$

Multiplication by the second factor gives the two terms in the radial bracket, including the antisymmetric term $l_i m_j-m_i l_j$. The derivative in the direction $N^\perp$ differentiates the angle of $N$ at rate $1/R$, yielding the last term. This is a first-order Taylor expansion of the **integrated** expression justified in section 3. Applying a distributional front formula separately at two nearby radii without this common-time expansion would lose a term.

For example a single axial pair translated together along $N$ by one pitch with $w_1=0$ has a change $-\pi K^2/(2cR^2)+o(R^{-2})$ in its quadratic comparison. The same result holds when the two radii each use a window flat across both arrivals. For path comparisons sum the formula over ordered pairs of the path's signed edges.

## 5. The released probe

For a source edge in dual direction $a$ and a probe pair of consecutive dual directions $b,b'$ the separation vectors of the unit kernels are $RN+(b-a)/2$ and $RN+(b'-a)/2$. A common sign change in the two writes leaves the quadratic term fixed. Average over the six source edges. The source offset $-a/2$ cancels by pairing opposite edges since the quadratic expression is even in $a$. The second moments of $a$ along $N,N^\perp$ are $1/2,1/2$, with zero mixed moment. The leading $1/R$ term summed over probe corners against $v_j$ vanishes by opposite corners.

At each corner write $x_b=b\cdot N,\ y_b=b\cdot N^\perp$ and let $b,b'$ range independently over $b_j,b_{j+1}$. For that ordered pair the averaged $B_{12}$ with $w_1=0$ is $(x_b^2/8-y_b^2/4)x_{b'}$. There is an equal total from $B_{21}$ on summation. Thus the corner contributes the scalar

$$
 S_j=\frac{(3\sum_b x_b^2-4)\sum_b x_b}{4}.
$$

With $\alpha_j$ the angle of its bisector to $N$, $\sum_b x_b=\sqrt3\cos\alpha_j$ and $\sum_b x_b^2=1/2+\cos^2\alpha_j$. Consequently

$$
 \sum_j v_j S_j
 =\frac{N}{4}\sum_j \cos^2\alpha_j(3\cos^2\alpha_j-5/2)
 =-\frac{3N}{16}.
$$

The perpendicular sum is zero by the vanishing angular harmonics of orders two and four over the six directions. The ordered-pair expression enters the quadratic term of $\cosh$ with factor $q^2p^2/2$. Combining with $-v_j\Delta E_A F_2/6$ in section 1 and $-\pi K^2/(2cR^2)$ in section 4 gives the stated $-1/128$ coefficient. This comes from the acceleration readout itself. No identification of a work slope with a force has been used.

There is an independent timing control. If the common window is not locally flat, with $\phi(1)=1$, the same angular sum replaces $3\sum_b x_b^2$ by $(3-w_1)\sum_b x_b^2$. The inward coefficient is multiplied by $1+5w_1$. In particular a sufficiently steep falling exposure reverses the change. This is why the plateau and the release protocol are part of the claim.

## 6. A finite-sphere sequence

The statement transfers to actual fully enrolled c2 spheres with sufficiently separated scales. Let $L=2^{\rm level}$ be the number of pitches per coarse edge. Place both groups in an interior patch of one coarse triangle, at least a fixed multiple of $L$ from its boundary. Let $R\to\infty$ with $R^4/L\to0$. This is a sufficient condition. No optimal scale separation is claimed.

For unit edges anywhere in a smaller patch, the difference of equal-slot c5 displacement products between sphere and plane is $O(L^{-1})$. The difference of longitudinal projector entries is $O(L^{-2})$. To recall the estimates, for the sphere-minus-plane heat kernel with a unit difference in each endpoint, [sections 1–2 of the mesh proof](../mesh_limit/LIMIT.md#2-a-local-derivative-bound-and-the-short-and-long-tails) give the uniform bound

$$
 C_j(1+t)^{-2}\min\{1,(\sqrt{1+t}/L)^j\}
$$

for arbitrary fixed $j$. Here $t$ is a heat integration variable. Only the two faces of each individual difference have to be adjacent. Integrate against $t^{1/2}$ for the $w^{-3/2}$ part of the c5 covariance and against one for the transverse projector sandwiching $w^{-1}$. The short and long tails give the two orders above. The analytic factor $(1-w/36)^{-1/2}$ in the covariance contributes $O(L^{-3})$ to the difference beyond the leading part, by the power-series estimate in [section 4](../mesh_limit/LIMIT.md#4-pass-through-the-actual-c5-covariance). Both charts have the same incidence in the patch. All comparisons use zero-sum face differences, so the constant mode drops out.

For $n=O(R)$ the imaginary part of $H$ is exactly the same on the two charts. The electric pilot is local and its dependence cone stays inside the common patch. For the real part apply $\cos(n\theta)=T_n(1-w/18)$, a polynomial of degree $n$ in the chart stiffness, to one endpoint difference. Its coefficients on the patch are translates of a single polynomial kernel because no path reaches the irregular sites. Its spatial support has $O((1+n)^2)$ entries and their squared sum is at most one by the spectral norm on the plane. The sum of absolute coefficients is thus $O(1+n)$. This gives a uniform error $O((1+n)/L)$ on the real part of the retarded kernel.

The neutral charge paths are of bounded length at each end. Their longitudinal energies therefore have errors $O(L^{-2})$, including the self terms whose exact planar symmetries need not hold on the sphere. The phase errors are $O(R/L^2)$. The one- and two-hop visibilities change by $O(L^{-1})$. The exact trigonometric and hyperbolic functions used above have bounded first derivatives on the resulting bounded arguments. The full error over $O(R)$ slots is $O(R^2/L)=o(R^{-2})$. This proves the asserted limit on that sequence. It does not give a numerical remainder at any particular low level.

## 7. Finite nonzero exposure

For the common schedule above, let $T$ be the last pre-release comparison index. Include slots $0,\ldots,T$. Use $D(\epsilon)=\Delta\ddot X(\epsilon)$ for the difference of the initial acceleration vectors. At zero rate the two source orders are orthogonal material records that remain parked. Summing over them leaves equal probe readings on opposite real sign preparations, so $D(0)=0$.

The operator giving any unit component of the initial acceleration compressed to the six launch positions has norm at most one. Indeed the corner comparison extended by zero outside its two endpoints is a dressed interchange of norm one. Each corner enters with vector coefficient $v_j/4$ before taking its expectation. The pair weight $1/3$ gives the $v_j/12$ visibility formula of section 1. Return terms cancel by the local mean position identity. Thus the norm is bounded by $\sum_j |v_j|/4=\sqrt3/2$. This is a bound on the compressed operator even when the source has entangled the field with the probe.

The source gate at each slot is generated by a dressed odd projector times a weight in $[0,1]$. The load difference on this seam is zero. For the pre-release product $U(\epsilon)$ the product rule and unitarity give $\|U'\|\le T+1$ and $\|U''\|\le(T+1)^2$, including the terms differentiating one slot twice. Intervening field steps are unitary and independent of $\epsilon$. For a compressed acceleration component $Q$, the second derivative of $U^\dagger Q U$ has norm at most $4(T+1)^2$. Taking the difference between two preparations costs at most another factor two. The same bound holds after averaging settings. Taylor's formula applied in every unit direction gives

$$
 \left\|\frac{D(\epsilon)}{\epsilon}-D'(0)\right\|
 \le 4(T+1)^2|\epsilon|,\qquad \epsilon\ne0.
$$

In particular a common nonzero plateau exposure $\epsilon(B)=o(B^{-4})$, for example $(1+B)^{-5}$, makes this error $o(R^{-2})$ throughout $B\le R\le2B$, since $T=O(B)$. The normalized finite comparison then has the same leading coefficient. For a given band this uses one exposure for every receiver. The unnormalized change is smaller by the factor $\epsilon(B)$. This bound concerns the source exposure. It gives neither a fixed-intensity large-distance law nor a bound on errors from finite probe dwell, detector counts or timing calibration.

## What observers can distinguish

The comparison gives a signed, causal, inverse-square change of the **initial** release acceleration per source exposure rate, in the stated screen range and hand units. A receiver needs the same phase preparation, compact compensation, optical calibration and clock correspondence on all trials. At fixed finite radius and duration the one-sided comparison uses repeated preparations with the source rate held constant across the tested distances.

As a control use two distinct colours at the source seam with the third colour and the lower outside it. Both orders have identical charges and a zero electric write. The equal-sign and opposite-sign combinations have a unit work gap. Mixing these signs in proportions $(1\pm F_A)/2$ in the two preparations matches the original gap exactly. The source exchange then acts entirely on the colour labels and the retarded acceleration contrast is zero at every slot. Thus this release cannot identify the source work alone as a universal active mass. A recoil and rest calibration of the same freely moving body, a physical range and clock conversion and evidence for a sustained mass response independent of electrical preparation are separate from this theorem.
