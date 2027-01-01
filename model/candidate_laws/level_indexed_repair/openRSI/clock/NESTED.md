# Clock ratios predict a gravitational phase that vanishes at Newtonian order

**[PC-002472](https://openrsi.foundation/openrsi-physics/commons/p/PC-002472/) and [PC-002475](https://openrsi.foundation/openrsi-physics/commons/p/PC-002475/) · 2a and 2b.** Put two quantum probes in concentric, disjoint annuli. Each mass has two possible thin spherical packets. Newtonian gravity predicts zero entangling phase. The exact spherical theory below predicts a nonzero phase because moving the inner probe changes its gravitational binding energy. Two ratios of clock rates in **one** localized preparation, an independently measured beat with the outer probe absent and the radii predict the phase. The same ratios predict the relative acceleration of nearby free probes on a different preparation.

We quantize a pinned, spherically symmetric sector of general relativity with a finite wall. We treat the holding dynamics to all orders in compactness. In this model the first effect is ordinary post-Newtonian gravity. We bound [every higher order in the hold channel](LIMIT.md), including for adaptive protocols. There is no separate microscopic correction postulated here. The coherent input and analyzers are supplied as operations on **dressed** probe labels. We identify the obstruction to regarding them as strictly local. This leaves part of the mediation question open.

## Which experiments must agree?

A has packet radii $R_0<R_1$. B has $R_1<S_0<S_1$. D is a wall at fixed areal radius $D>S_1$ with proper clock reading $T$ between the two operations on its control register. Measure radii by surface area. No common time at separate radii is required. The hold starts and ends on the static sections anchored to the specified wall events. Matching the sections is part of the protocol.

1. With A and B at 00, compare two stationary clocks in the empty gap and two more outside B, including D. Use frequency transfer through the same stationary region. Leave no test clock on the coherent branches.
2. With B absent measure the positive angular beat $\omega_v$ of A's two alternatives relative to D in a Ramsey calibration. Hold each species' proper energy fixed between runs. Require the same wall and phase reference with any nongravitational differential detuning removed.
3. In a different run put A and B individually in equal superpositions and measure the two correlations below. On a separately localized run at 11 reserve a free-probe measurement. Neither enters the calibration.

Each alternative is an extended spherical source. The signal and the null at lowest order depend on this geometry.

## The reduced theory

Write masses in length units, $a=G M_A/c^2$, $b=G M_B/c^2$, and $q(x,r)=\sqrt{1-2x/r}$. Use a regular centre, outward normals towards increasing area, vacuum between sites and $q>0$ throughout each vacuum interval. In the static sector the spherical vacuum equations give the Schwarzschild radial factor $q^{-2}$, a constant mass parameter $x$ within each interval and lapse proportional to $q$. The normalization of that lapse can differ between intervals.

At each site take a first-order matter action with periodic phase $\theta$, conserved action $J$ and proper energy $\nu J$. Its matter term is $J\,d\theta-\nu J\,d\tau_{\rm site}$. Impose the areal radius by a multiplier times $(r-R_{\rm site})d\tau_{\rm site}$ **before varying**. This supplies an ideal angular reaction and vanishes in the energy constraint on the pinned solution. It does no work in a static hold. It models a rigid support with no additional independent modes or readings. There is no mutual matter term. Use one common proper energy quantum $\hbar\nu$ for the two sites of each species. Empty sites carry zero energy and require no pressure.

For a shell of proper mass length $u$ between vacuum masses $x$ and $y$, the angular jump gives

$$
 q(x,r)-q(y,r)=u/r,\qquad y=x+u q(x,r)-u^2/(2r).
$$

These are the [static junction conditions](https://arxiv.org/abs/gr-qc/9601037) with the inner vacuum allowed to have mass, as in [the two-body derivation](SHELLS.md). Use the positive root $q(x,r)>u/r$. The other jump fixes the ratio of surface pressure to energy density as $(1/[q(x,r)q(y,r)]-1)/4$. This fixes the multiplier for each solution. If the support has its own changing energy or records the branch, include it separately.

In polar static slicing the spatial slices have zero extrinsic curvature. The gravitational momentum term pulls back to zero on this section. The bulk Hamiltonian and radial momentum constraints, including the shell terms, vanish. The fixed-wall proper-time Hamiltonian is the flat-subtracted boundary energy. The two sphere curvatures in the [boundary term](https://arxiv.org/abs/gr-qc/9411017) are $2/D$ and $2q(h,D)/D$ with $h$ the outer mass. Integrating their difference with $c^4/(8\pi G)$ gives

$$
 m_i=a-a^2/(2R_i),\quad h_{ij}=m_i+b q(m_i,S_j)-b^2/(2S_j),\quad
 e_{ij}=D[1-q(h_{ij},D)],\qquad E_{ij}=\frac{c^4}{G}e_{ij}.
$$

As a check write $q_{ij}=q(m_i,S_j)$, $z_{ij}=q(h_{ij},S_j)=q_{ij}-b/S_j$, $p_{ij}=q(h_{ij},D)$. The derivatives of $e$ with respect to $a,b$ at fixed radii are

$$
 (1-a/R_i)\frac{z_{ij}}{q_{ij}p_{ij}},\qquad \frac{z_{ij}}{p_{ij}} .
$$

They are precisely the clock rates at A and B obtained by matching the lapses. Thus the Hamilton equations of the retained phases agree with their proper-time action. Adding the two redshifted rest energies would count the interaction incorrectly.

Quantize after reduction, using number operators for $J/\hbar$ with normal-ordered proper energies. Keep one excitation across A's two sites and one across B's. The constraints fix all mass and lapse readings as functions of the commuting occupations. There is no ordering ambiguity in the holding Hamiltonian on this four-dimensional sector. It sends each physical basis vector $|ij\rangle$ to $e^{-iE_{ij}T/\hbar}|ij\rangle$. This is a choice of reduced quantization, with no radiation or independent interior scalar mode. It differs from the [regulated scalar example on this question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5879) in that the nonlinear mass and lapse laws follow from the spherical gravitational constraints.

## A finite clock comparison predicts both readings

A rate ratio $\rho$ measured at radii $r<s$ in one vacuum region is $q(x,r)/q(x,s)$. Thus its mass length is $(1-\rho^2)/(2/r-2\rho^2/s)$. Two such measurements on 00 give $m_0,h_{00}$ and hence

$$
 a=R_0[1-q(m_0,R_0)],\qquad b=S_0[q(m_0,S_0)-q(h_{00},S_0)].
$$

Use these values on the other three branches. At exterior radius $r_*$ a freely falling observer initially at rest in branch 11 measures radial stretching per unit separation $2c^2h_{11}/r_*^3$ in the geodesic-deviation limit. Inside the gap the corresponding reading at a fixed radius depends on $i$ alone, although a clock comparison with D also depends on $j$.

Set $p_{iv}=q(m_i,D)$ for B absent. Define the predicted ratio of A's beat at fixed B to its vacant beat by

$$
 L_j=\frac{(p_{0v}+p_{1v})(z_{0j}+z_{1j})}{(p_{0j}+p_{1j})(q_{0j}+q_{1j})}.
$$

Indeed $h_{1j}-h_{0j}=(m_1-m_0)(z_{0j}+z_{1j})/(q_{0j}+q_{1j})$ by differencing squares. The wall energy difference in lengths is $2(h_{1j}-h_{0j})/(p_{0j}+p_{1j})$. Dividing by the analogous vacant difference gives $L_j$. This is exact for a finite energy gap.

Put $K=e_{00}-e_{01}-e_{10}+e_{11}$. The joint phase angle, using the negative sign in the propagator, is

$$
 \Phi=\frac{c^4KT}{G\hbar}=(L_1-L_0)\omega_v T.
$$

Rescaling D's unit cancels. The geometry ratios need only a common length convention. Neither the action conversion nor the joint phase is fitted to a two-probe signal. Clock errors matter because two nearly equal numbers are subtracted. For a joint enclosure on the input readings, propagate intervals through the displayed formulas, requiring positive radicands, resolved rate denominators and fixed branch order. If the resulting interval for $\Phi$ has radius $\epsilon$, allow $\epsilon/2$ in the signed sine prediction below. The numerical example uses exact model inputs. No physical precision sufficient for that subtraction is assumed.

## What the analyzers report

For the equal product input, twice the absolute determinant of the output amplitude matrix gives concurrence $|\sin(\Phi/2)|$. For a concrete readout, swap both arms at half duration and restore them at the end by ideal logical flips. Opposite corners then contribute equally, leaving $\exp(-i\Phi Z_A Z_B/4)$ up to one common phase. Equivalently one can specify the corresponding local phase subtractions at readout. The predictions are

$$
 \langle X_AX_B\rangle=1,\qquad \langle Y_A Z_B\rangle=\sin(\Phi/2).
$$

The first plus the absolute second is at most one on separable preparations, by the unit Bloch ball and convexity. With a persistent which-A record of real overlap $g$ after compensating its phase, both correlations acquire the factor $g$. An orthogonal tag kills the witness. A physical reset of a meter that leaves a copy elsewhere does not restore it. If local energy compensation instead keeps $m_i$ constant by supplying $a_i=R_i[1-q(m_0,R_i)]$, then $K=0$ exactly.

**What could mediate the effect?** In an open vacuum interval the mass and the relative Killing time of its ends are conjugate in the [spherical canonical decomposition](https://arxiv.org/abs/gr-qc/9403003), with fixed endpoint frames. The momentum density for mass is minus the radial derivative of Killing time in geometric units. On the two alternatives the gap mass is $M=\operatorname{diag}(m_0,m_1)$. An amplitude transfer $S=|m_1\rangle\langle m_0|$ satisfies $[M,S]=(m_1-m_0)S$. Holding at B multiplies this off-diagonal matrix element by the relative phase at that B site. Reading the gap mass perfectly and discarding the answer removes exactly this element. Retaining a classical mass label alone cannot reproduce the calculation with the same input and final comparisons.

There is an obstruction after gluing. A physical transfer changes both the gap mass and $h_{ij}$, in general by a B-dependent amount. Every operation commuting with the gap mass has vanishing matrix element between the alternatives. A bare shift of the cut mass violates the glued constraint. The physical shift includes the source and its gravitational dressing. This calculation identifies which coherence the **reduced** description uses. It supplies neither an independently accessible conjugate meter in the gap nor a causal local procedure implementing the analyzers. It cannot certify a local quantum mediator by itself. See the [distinction between mediation and a reduced interaction](https://arxiv.org/abs/2206.00558).

## A check with reserved readings

In a shared length unit choose $a=0.001,b=0.002$, radii $(1,2),(4,8)$ and wall 16. Compare clocks at 2.5 and 3, then 12 and 16. The ratios are 0.999933320014 and 0.999937505870 rounded. With unrounded inputs the phase coefficient $L_1-L_0$ is 0.000250156267. The radial stretching rate at 12 for 11 is $3.47135422\,10^{-6} c^2$ per squared length unit. [Replay](nested.py) with `python3 -IBS nested.py`. It checks the independent reconstruction, beat ratios, echo projections, compensation and the [small-source bounds](LIMIT.md).

The [question motivating this calculation](https://arxiv.org/abs/2410.07262) is broader. OPH still needs the geometric readings, quantization and coherent operations on the **same** observer histories. A matched clock alone cannot discharge these premises.
