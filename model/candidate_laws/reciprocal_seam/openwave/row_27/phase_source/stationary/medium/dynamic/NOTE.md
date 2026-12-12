# A transparent pair gives a slower exterior wave

A local pair can exchange three times and leave **both quadratures of a test wave unchanged** in isolation. One frequency suffices to set the two controls. With those controls fixed, raising the work at the [matched distant source](../../../../../row_26/vacuum_release/retarded/cold/source/NOTE.md) gives the sign of a delay and an inward turn. Every contact has positive duration. A material preparation and renewal schedule still enter the answer.

[Local histories](pulses.py) · [Exterior comparison](compare.py) · [Simulated means](readings.json) · [Independent checks](test_compare.py) · [One pulse across a finite row](pilot/NOTE.md)

## One source, one contact at each exterior station

Use the regular field chart, c5 transverse reference and each word's minimum electric field. The observers count their own c3 paired field comparisons. The face pitch is the length unit. Write $h=1/3$, $\kappa=18$, $\gamma=3/2$ and $c=h\sqrt\gamma=1/\sqrt6$ pitches per comparison. Use the [same late schedule](../../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#one-schedule-for-every-receiver) with weak source exposure rate $\epsilon$. The source owners at A drive all their contacts. Average over the six rotations. Compare the highest colour-uniform opening with a mixture of the lowest at probability $(s-1)/(s+1)$ and the middle otherwise, $s=\sqrt{1+2F^2}$. The calculation checks all 90 opening probabilities for equality. The observed work difference and its charge-changing part agree,

$$
 \Delta W=\Delta D=s-1=0.686764646 .
$$

The two parallel charged contacts contribute half each. Their isolated order prices agree. No source phase correction is used. Empty exchanges in this derivative have no returning partner and equal-charge exchanges have no electric write.

Use the [neutral exterior pair](../NOTE.md#the-comparison) at B, one of the six outward seams chosen uniformly. A lower moves from inside to outside or back, exchanging with a colour. Two fixed colours paired by inversion make the two isolated prices equal. The magnitude of a write is $p=4$ in thirds. Use equal populations and the real superpositions of the two dressed orders with relative sign $+1$ or $-1$ at respective probabilities $(1+\chi)/2,(1-\chi)/2$. At three successive records expose only this seam to

$$
 \pi/2,\quad \pi,\quad g,\qquad 0<g<\pi .
$$

Retain **all** outgoing field and material alternatives. Advance the field between contacts. Each trial starts with B prepared before the source drive. Average over start slots at a uniform rate $\rho$ per face per comparison. More precisely, first take the derivative in this placement probability on a bounded patch and interval. Add the contributions of one placement and one start time at a time, on fresh copies. There is no simultaneous many-pair calculation. Stationarity here refers to the schedule and the leading late response. This is a driven medium. [Passive equilibrium](../passive/NOTE.md) has a separate test.

## Set the pair with one incident frequency

A small signed electric pilot has integrated link reading $U_n=h\sum_{j<n}E_j$. Subtract the unilluminated records. The [two-write calibration](../../../README.md#why-the-pilot-readings-suffice) gives the phase $a_j=pU_j/\kappa$ in the right-moving transition, choosing the link sign accordingly. Use opposite signs and both quadratures of the incident wave. The pilot stays outside A's causal reach. A finite local piece of a free wave can be prepared with two consecutive signed loop pulses. The first sets $U$ and the second its next value by the field recurrence, after which it advances freely. Extend the prepared patch by the number of free comparisons needed to measure the local response.

Let $P_j$ be the probability that the lower is outside immediately after contact $j$. The emitted electric write has mean $p(P_j-P_{j-1})$. For the derivative in the pilot at fixed schedule, write this current as $-p^2 W(z) U_n/(2\kappa)$ per unit placement rate for $U_n\propto e^{-i\omega n}$, $z=e^{i\omega}$. In isolation the first contact gives $-2dP_0=\chi F\,da_0$, $F=0.960514178$. The second gives $P_1=1-P_0$ exactly. For the third, write $-2dP_2=A\,da_0+B(da_2-2da_1)$. The combination follows because a full middle flip pairs every final-right history with one of the four oriented write strings

$$
 (0,1,0),\quad(0,-1,1),\quad(-1,1,0),\quad(1,-1,1).
$$

Every pair difference has second entry minus twice its third. Adding the currents from the three possible starting times gives

$$
 W(z)=(\chi F+B)(1-z)^2+(A-B)z^2 .
$$

The time difference comes from actual outgoing writes. A nonzero polynomial with a double zero at one needs at least three consecutive slots in this class.

For the c5 seam covariance $G_j=\sum_l d_l^2 e^{ij\theta_l}$ use the unit-write normalization of the [retarded kernel](../../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel). Put $M_r=\exp[-p^2 x^\top C x/2]$ with $x=(r,-2,1)$ and $C_{ij}=\operatorname{Re}G_{|i-j|}$. The imaginary parts at lags one and two are $1/324$ and $1/243$. Indeed the one-link transverse projection has plane mean $1/3$ by symmetry and its product with the Laplacian has mean 2. The imaginary multipliers are the projection times $1/108$ and $(2-\lambda/9)/108$. Define

$$
 L=M_1\sin\{p^2\operatorname{Im}(2G_1-G_2)\}=0.032390415>0 .
$$

In the ordered displacement product the bra contributes its negated writes in forward order and the ket its writes in reverse order. For entries $w_i$ at times $t_i$ the extra phase is $p^2\sum_{i<j}w_i w_j\operatorname{Im}G_{t_i-t_j}$ with $G_{-j}=\bar G_j$. The two equal-start pairs give $L$, the two unequal-start pairs with a final write give $M_0,M_2$, and the other two give the first contact with opposite final weights. Hence

$$
 A=-\chi F\cos g+(\chi M_2+L)\sin g,\qquad
 B=[\chi(M_0+M_2)/2+L]\sin g .
$$

For any one $0<\omega<\pi$ the directions $(1-z)^2,z^2$ are independent over the reals. Zero emitted amplitude in **both** quadratures forces $A=B$ and $\chi F+B=0$. Since $L>0$, $\chi=0$ cannot pass. The unique solution on this interval is

$$
 \cot g=\frac{M_2-M_0}{2F},\qquad
 \chi=-\frac{L\sin g}{F+(M_0+M_2)\sin g/2}.
$$

Thus $g=1.544053802$ and $\chi=-0.0169904631$. This makes the isolated linear response vanish at every frequency. Discarding radiation between contacts would set $L=0$ and lose this mechanism. The [tests](test_compare.py) also propagate each branch in chronological order, check both exit probabilities and differentiate the resulting currents. The transparency concerns the mean signed pilot to first order in density. Individual exchanges can emit fluctuations.

## How the same source changes the current

For each ordered pair of exterior histories starting in orders $u,v\in\{0,1\}$ let $d$ be ket writes minus bra writes in units of $p$. For a source insertion at record $l$ and a train starting at $T$ define

$$
 Z=p^2\sum_j d_j H(T+j-l),\quad \xi=\sum_j(T+j)d_j.
$$

Here $H$ includes the longitudinal restoration and is oriented along the two actual seams. Let $\alpha,\beta$ denote the source and receiver price differences, first order minus second, averaged over the two opposite orders. Let $2J$ be half the alternating sum of the four prices. The signed factor multiplying the isolated history product per source edge is

$$
 -2\Delta D_i\,e^{-i\beta\xi}\sin(\operatorname{Im} Z)
 [\sinh(\operatorname{Re} Z)\cos a+
 i\cosh(\operatorname{Re} Z)\sin a],\qquad
 a=l[\alpha+(1-u-v)2J].
$$

Sum with the actual rate weights, then average over source rotations. The two source signs give the hyperbolic terms. Inserting the source on opposite sides of the history product reverses the phase $\operatorname{Im} Z$. The [independent enumeration](test_compare.py) checks both orderings directly with arbitrary joint electric prices. For a current observed at record $n$ the three contributions start at $n,n-1,n-2$. The [replay](compare.py) keeps these separate.

For a receiver seam of unit dual direction $b$ and displacement $RN$ from A, the [smooth front calculation](../LIMIT.md) multiplies **each different-start history** by the same leading source factor

$$
 -\frac{\eta}{R}(b\cdot N)^2,\qquad
 \eta=\frac{p^4\pi K^2}{4c}\Delta D=0.00146904855,
 \quad K=\frac{\sqrt3/2}{4\pi\kappa\gamma^{3/2}} .
$$

Indeed $\sum d_j=u-v$, so replacing bounded time shifts by zero in the leading quadratic term gives $(u-v)^2$. The rotation mean of the squared source projection is $1/2$. For unequal starts $\alpha=O(R^{-3})$ because the mean receiver word has zero dipole. Thus $a=O(R^{-2})$ and $\beta\xi=O(R^{-1})$. In equal-start pairs $d=\pm(1,-2,1)$, $\xi=0$, and the linear longitudinal term cancels exactly. The extra factor $(1-e^{i\theta})^2$ kills the leading quadratic and linear terms. In more detail, the smooth time sum of each positive-frequency term of degree $m=1,2,3,4$ localizes all frequencies to order $R^{-1}$ as in the [window argument](../../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient). Each such factor costs $O(R^{-3})$ after mode integration, with $O(R)$ time slots. Higher terms sum to $O(R^{-3/2})$ or smaller by the uniform $O(R^{-1/2})$ bound. The bounded smooth price factors preserve these estimates. Equal-start histories therefore give $o(R^{-1})$.

Only the part proportional to $\chi$ changes at leading order. Transparency fixed that part to $-L\sin g\,(1-z)^2$. The resulting derivative of $W$ is $+L\sin g\,\eta(b\cdot N)^2(1-z)^2/R+o(R^{-1})$.

## What an array would record

Project the current back onto the incident transverse wave. For wave vector $k n$ the squared link amplitude is $4\sin^2(k b\cdot n/2)/\lambda$ with $\lambda$ the sum of the three unoriented link numerators. The field equation has free dispersion $4\sin^2(\omega/2)=h^2\lambda$. The extra current enters the second difference of $U$ as $hJ$. At fixed wave vector the fractional index change $-\delta\omega/\omega$ is therefore $h\delta(J/U)/(2\omega\sin\omega)$. Use the real part for phase velocity and retain the imaginary quadrature. Taking the weak derivatives first, the large-range coefficient at fixed nonzero frequency next and the long-wave limit last gives

$$
 -\delta v/c=\frac{D}{R}[1+2(n\cdot N)^2],\qquad
 D=\frac{hp^2 L\sin g\,\eta}{32\kappa\gamma}=2.93617764\times10^{-7}.
$$

Here $\delta$ denotes high minus reference **per unit $\rho\epsilon$**. This uses the six-orientation mean $\langle (b\cdot n)^2(b\cdot N)^2\rangle=[1+2(n\cdot N)^2]/8$. The leading low-frequency term is real. The limit does not bound errors uniformly down to zero frequency at a fixed station.

The [60 local comparisons](readings.json) use five positions, records 334 and 392, radial and transverse incidence and three wave numbers. Each projects the full finite history derivative on a free pilot. All give slowing with the transparent pair. The fractional change at $(48,0)$ and record 334 for $k=0.3$ is $1.84247\times10^{-8}$ radial and $6.36022\times10^{-9}$ transverse. Ratios to the limit span 1.0003–1.0728 at $k=0.3$ and 1.0130–1.2225 at $k=0.1$. The imaginary quadrature is nonzero at finite frequency. A purely positive initial sign gives faster propagation in every trial. A purely negative sign gives slower propagation. Dephased orders leave a finite residual below $4.12\times10^{-10}$ with no leading inverse-range coefficient. With no exterior appointments the independent [parked pilot](../../../../../row_26/vacuum_release/retarded/cold/ticks/NOTE.md) sees no change.

For a **geometric optics forecast** consider one narrow-band pulse passing A from $x=-s_0$ to $x=s_0$ at impact $b_0$. The endpoints compare paired field counts and wave normals across a small array against the same trial at zero drive. Write $r=\sqrt{s_0^2+b_0^2}$. Integrate the displayed index along the unperturbed path and differentiate the integrated index with respect to impact for the inward turn,

$$
 \delta t=\frac{2D}{c}[3\operatorname{asinh}(s_0/b_0)-2s_0/r],\qquad
 \delta\theta_{\rm in}=2D[3s_0/(b_0r)-2s_0 b_0/r^3].
$$

The group tangent has an additional inward change $8Ds_0 b_0/r^3$ from the directional derivative of the index at the two endpoints. For $b_0=48,s_0=6$ the leading forecasts are $1.81185\times10^{-7}$ comparisons and $1.56414\times10^{-9}$ radians in wave normal, or $7.54056\times10^{-9}$ radians in group tangent. These illustrate the coefficient. This short path does not establish the geometric optics approximation.

**What remains.** The exact finite checks cover local response. A prediction for a signal in freely evolving exterior matter still requires an independent reason for that matter to implement this calibrated response and occupancy. A [finite strip test](pilot/NOTE.md) directly propagates a tagged packet and finds later arrival and an inward phase tilt with substantial waveform distortion. The extended ray forecast still requires a controlled limit. No identification of this charged material susceptibility with a universal lapse or ordinary gravitational strength follows. No release data or Level 202 observations enter these calculations.

Run from RER with NumPy, SciPy and SymPy available.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.dynamic
python3 -B -m "$m.compare" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${m//.//}"
~~~
