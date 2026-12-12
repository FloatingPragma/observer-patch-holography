# Why a loop loses two powers of range

This is an analytic extension of [the retarded calculation](../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md) on the regular plane. Take all weak derivatives at finite observation horizon first. The [apparatus](NOTE.md) specifies the observables and controls. The argument does not invoke an ambient metric.

## Two visibility measurements

For a source edge with unit dual direction $a$, use the complex retarded kernel $H(a,b)$ for a unit receiving write. This includes the longitudinal phase. It is linear in the signed write. With $b_j$ the six unit radial directions, define

$$
 H_d=H(a,b_j)-H(a,b_{j+1}),\qquad
 H_l=\sum_{i=0}^5 H(a,b_i).
$$

The common face terms cancel for the outward edge, whose dual vector $b_j-b_{j+1}$ has unit length. A full face circulation has zero first moment. The electric longitudinal projection of $l$ is exactly zero. With $Q$ the source charge in thirds, use $z=Qp(H_d+rH_l)$ for the three receiving routes $r=0,1,-1$. At lag $n=T-s$ the source contribution to the visibility derivative is its adjacent swap mean $h_i F_{1i}/3$, times the isolated receiver visibility, times

$$
 \operatorname{Im}\{\cos\alpha\cos\beta\cosh z+
                     \sin\alpha\sin\beta\sinh z\}.
$$

This follows by summing the two source and receiver orders in [the signed product](../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel). The probe alternatives have equal real amplitudes. The extra circulation changes only the transverse write. The code averages the spectator phases exactly. For the four cross energies of the active endpoints, $\alpha$ is $s$ times the source difference averaged over the two receiver orders, while $\beta$ is $T$ times the receiver difference averaged over the two source orders. The mean receiver neutral word has zero dipole by inversion. The source words are individually neutral. Hence $\alpha=O(R^{-2})$ and $\beta=O(R^{-1})$ with all fixed derivatives in scaled lag. Isolated source costs are compensated as in the [group calculation](../../../../row_26/vacuum_release/retarded/groups/SCANS.md).

For a pure unit circulation instead, put a lower on an outside owner and a colour on each of its three neighbours. The inside colour can tour the face, the other five face owners being upper. The minimum electric field is the gradient of a potential supported on the outside owner, with zero interaction with every distant source word. Compare the coherent identity and full tour in a two-arm visibility test. This measures $\operatorname{Re}\langle W(l)\rangle$ without selecting a material exit. A coherent path control is required. The insertion formula uses $z=QH_l$, $\alpha=\beta=0$ and isolated visibility $L^{1/p^2}$. The two signs of the circulation in the real part play the role of the two receiving orders. This comparison measures a visibility, without assuming that the tour alone changes a passing wave.

## Tail control

Write $\gamma=3/2$, $c=\sqrt\gamma/3$, $A=\sqrt3/2$ and $K=A/(4\pi\kappa\gamma^{3/2})$. The [lattice bound](../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#2-uniform-bound-on-the-regular-lattice) can be strengthened to $H=o(R^{-1/2})$ uniformly on the smooth window. Here are the details needed for the loop term.

Near zero the angular estimate out to radius $\delta$ contributes $O(\sqrt\delta R^{-1/2}+R^{-1})$. Away from zero each fixed gradient level of the dispersion has finitely many points. In the linked notation set $t=\cos^2 s_0$, $w=\lambda/4=2-t-\cos s_0\cos z_0$ with $s_0=k_x/2,z_0=\sqrt3 k_y/2$. Squaring the two fixed gradient components of $2\arcsin(\sqrt w/3)$ gives, for constants $d,e\ge0$,

$$
 t-(2-t-w)^2=d\,w(9-w),\quad
 (1-t)(t+2-w)^2=e\,t w(9-w).
$$

The polynomial resultant in $t$ is nonzero at $w=9$. The second polynomial there has roots $1,7$, neither a root of the first. Thus only finitely many $w$ and $t$ can occur. If $\cos s_0=0$, the unsquared $s_0$ component fixes $\cos z_0$ up to sign. This proves finiteness on a reciprocal cell.

For any sequence of lags and observation directions pass to a subsequence on which the linear phase gradient divided by $n$ converges. Cover the finitely many stationary points of the limiting phase away from zero by arbitrarily small boxes of width $u$. In each use a direction with second derivative bounded away from zero, as in the lattice bound. The one-dimensional second derivative estimate costs $O(R^{-1/2})$ per line, uniformly in the box width since the cutoff has bounded variation on each line. Integration in the other direction supplies $O(u)$. Elsewhere integration by parts gives $O_{\delta,u}(R^{-1})$. Shrink the boxes, then the zero neighbourhood. The longitudinal term is $O(R^{-1})$. This proves the little-oh estimate and bounds the sum of all terms of degree eight or higher by $o(R^{-3})$.

## Smooth sum and the coefficients

Insert the [same smooth cutoff before arrival](../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#one-schedule-for-every-receiver). For degrees through seven use the positive-frequency Poisson estimate in that calculation. In the zero alias each factor $H_d$ costs $O(R^{-1})$ and each $H_l$ costs $O(R^{-2})$ before the outer factor $R$. Indeed the latter has face symbol $\lambda$, replacing a first difference by a second difference. The nonzero aliases through degree six contribute at most $O(R^{-5})$. For degree seven only the odd part occurs, multiplied by $O(R^{-3})$, so the pointwise bound suffices. These estimates apply also to the smooth factors involving $\alpha,\beta$.

From the [quadratic front](../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#4-first-differences-of-the-front) the integrated imaginary part of $H_d^2$ is
$\pi K^2(a\cdot N)^2[(b_j-b_{j+1})\cdot N]^2/(2cR)+o(R^{-1})$.
A factor $1/2$ comes from the quadratic term of the hyperbolic cosine. The six source axes have squared projection sum three, cancelling the source denominator. The six exterior orientations have mean squared projection $1/2$. Thus for one group with $A_s=\sum_i Q_i^2 h_i F_{1i}$,

$$
 \langle\dot V_0\rangle=
 \frac{F p^2 A_s\pi K^2}{8cR}+o(R^{-1}),\qquad
 \dot V_\pm = L\dot V_0+O(R^{-2}).
$$

More precisely $\dot V_+-\dot V_-=O(R^{-2})$ and
$\dot V_++\dot V_--2L\dot V_0=O(R^{-3})$. Every surviving term in the latter contains at least two $H_l$ factors. In the local plane-wave projection a unit link contributes $O(|k|)$ and a circulation $O(|k|^2)$ for a fixed face amplitude. Relative to the scalar term the mixed and link remainders are bounded by $O((R|k|)^{-1})$ and $O((R|k|)^{-2})$. This is a statement about the local symbol in the overlap regime $R^{-1}\ll |k|\ll1$. Turning that symbol into a ray additionally uses the scale separation and geometric optics assumptions of the [forecast](NOTE.md#one-pulse-two-predictions).

For the pure loop the leading Fourier multiplier, with the common plane measure, is $\pm i(a\cdot k)/(2\kappa\sqrt\gamma |k|)$. It is the directional derivative of the kernel with multiplier $1/(2\kappa\sqrt\gamma |k|)$. The regulated radial integral of the latter is $K\gamma/\sqrt{R^2-(cn+i0)^2}$. Thus the loop factor at $t=cn/R$ is, up to orientation,
$K\gamma (a\cdot N)R^{-2}(1-(t+i0)^2)^{-3/2}$.
The low-frequency replacements after the smooth sum follow by the same integrable Schwartz majorant as for the edge. Bounded centre offsets give lower order. Square before removing the common regulator. For the window $\phi$ identically one near the front,

$$
 \int \phi(t)\operatorname{Im}(1-(t+i0)^2)^{-3}dt
 =\frac{\pi}{2}\left.\frac{d^2}{dx^2}
 \frac{\phi(\sqrt{1-x})}{2\sqrt{1-x}}\right|_{x=0}
 =\frac{3\pi}{16}.
$$

The source-weighted derivative of the pure loop visibility is therefore
$L^{1/p^2}A_s\,3\pi K^2\gamma^2/(32cR^3)+o(R^{-3})$.
A fixed finite number of groups multiplies the two leading coefficients by its count.

A fixed sequence of time-separated writes with zero total dual dipole also loses the leading inverse-range term in this smooth, quadratic channel. In the low-frequency part each time shift multiplies the symbol by $e^{i\tau\theta}=1+O(|k|)$ for bounded $\tau$. A canceled first moment stays canceled. The construction here retains a dipole in **each** of the three visibilities before combining their currents in the same appointment. No growing delay or tuning to the source distance is used.
