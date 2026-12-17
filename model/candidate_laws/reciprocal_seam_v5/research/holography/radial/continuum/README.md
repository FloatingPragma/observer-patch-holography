# A signed depth test on one regular hexagon

**2a · Effective field.** A team with the two calibrated surface channels below can approximate a time-smoothed measurement at signed normal displacement $Z$ using the centre and six planar neighbours. The angular calculation needs just the twelve vectors of the [booked slow band](../../band/README.md). They serve as integration nodes. No identification of a colour port with a light ray is required.

**What the law supplies.** The [primary comparisons](../README.md) admit an inverse for the sharp electric transfers on Levels 1–4. The [booked detector](../../band/README.md) resolves three signed components on Level 10. Its exact calibration gives the icosahedral Gram matrix. Neither record measures the two ordered Wick channels or their clock calibration. A third interior coefficient in the fitted wave does not identify $Z$.

**Additional hypotheses.** Use the regular planar face limit, its free Gaussian preparation, growing regional reference, and matched writes at unit signal speed in [prop:patch-scalar and thm:normal-translation](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex). Compare $A=\sqrt2:\!\phi^2\!:$ and $B=(4\pi/\sqrt3):\!\phi^4\!:$ with the prescribed subtractions. Their ordered two-point functions suffice for the norm estimate. The joint Gaussian conclusion uses independent receding patches followed by normalized averaging, or the separate long filter on completed readings of [prop:history-filter](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex). In that sector [prop:seam-fold and prop:seam-diamond](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex) identify $A=\Phi|_0,\ B=\partial_z\Phi|_0$ and match the scalar algebras on diamonds. The AdS interpretation folds both signs of $Z$ into two boundary conditions. The Maxwell sky theorem requires its own transverse currents and calibrated delays.

## Finite angular approximation

Take real smooth $h$ supported in $(-\tau,\tau)$ and a plane hexagon of radius $a>0$. Use $a$ as the **test separation** after taking the regular limit. Require $\tau+|Z|+a<R$ for a diamond of radius $R$. Define $r=1/\sqrt5$ and
$$
H_d^\pm(t)=\tfrac12[h(t+dZ)\pm h(t-dZ)],\qquad
c_0=(H_1^++5H_r^+)/6,\quad
c_1=(H_1^-+\sqrt5 H_r^-)/2,\quad
c_2=5(H_1^+-H_r^+)/6 .
$$
Take left primitives $g_1'=c_1,\ g_2''=c_2$. They have compact support because $\int c_1=\int c_2=\int t c_2=0$. Write $D_a A=2\sum_{j=1}^6(A_{a u_j}-A_0)/(3a^2)$ for the six unit hexagon directions $u_j$. Compare
$$
L=A_0(c_0+c_2)+B_0(g_1)-\tfrac32 D_a A(g_2).
$$
These are linear test weights. Ordered predictions require the corresponding joint measurements on matched preparations.

**Claim.** Normalize the shell norm by $E\,dE\,d\Omega/(4\pi)$ with positive frequency. For $M_j^2=\int_0^\infty E^{2j+1}|\widehat h(E)|^2\,dE$,
$$
\|L-\Phi_Z(h)\|
\le \frac{1/\sqrt7+\sqrt{13/75}}6 |Z|^3 M_3
 +\frac{a^2Z^2}{32} M_4 .
$$
In particular this bounds the error in the ordered contraction with any unit-norm test by Cauchy–Schwarz.

**Proof.** Put the polar axis through one calibrated vector. The twelve cosines are $\pm1,\pm r$ with multiplicities $1,1,5,5$. Their averages of powers through five equal uniform polar averages by symmetry and second and fourth moments $1/3,1/5$. Thus discrete projection on $1,\mu,(3\mu^2-1)/2$ is exact on quadratics and contracts sample RMS into angular RMS. Applied to $h(t+Z\mu)$ it gives precisely $c_0,c_1,c_2$. Subtract the quadratic Taylor polynomial of $e^{-iEZ\mu}$. The two remainder norms are bounded by $|EZ|^3/6$ times the square roots of the continuous and sampled sixth moments, $1/7$ and $13/75$.

On the shell the linear term uses $\partial_z\Phi$ and the quadratic uses $(3\partial_z^2-\partial_t^2)\Phi/2=(\partial_t^2-3\Delta_\parallel/2)A$. Integrating in time gives $L$ with $\Delta_\parallel$ in place of $D_a$. For planar momentum $p$, cosine remainder and $\sum_j(p\cdot u_j)^4=9|p|^4/4$ bound the stencil error by $a^2|p|^4/16$. The cosine difference in $c_2$ gives $|\widehat g_2|\le Z^2|\widehat h|/3$. This proves the bound. Finite meter errors are additional. An error $\epsilon$ per $A(g_2)$ reading can cost $12\epsilon/a^2$.

**2b · Independent phase comparison.** With the [matched paired probes of prop:paired-distance](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/PAIRED_OBSERVER_SPACE.tex), use weights $\alpha,\beta>0$ summing to one. For each node $n$ set $Q=E(1+n_x)$, $q_A=\alpha Q,\ q_B=\beta Q$ and
$$
k_A=E(\alpha n_y+\sqrt{\alpha\beta}\,n_z),\quad
k_B=E(\beta n_y-\sqrt{\alpha\beta}\,n_z).
$$
Then $Q/E\ge1-2/\sqrt5>0$. Substitution gives total momentum $En$ and energy $E$. Pure relative displacement predicts phase $E n_z Z$ at $Z=\sqrt{\alpha\beta}(y_A-y_B)$. This supplies a comparison under the paired apparatus. Equating its depth unit and orientation with the scalar test still needs a matched physical calibration.

## Reproduce the angular check

At $E=1,\ Z=a=1/2$ and unit temporal amplitude, the bound is below .01851. Numerical angular RMS errors are .003407 with both channels, .281543 omitting $B$ and .563069 reversing its sign. Run from RER with the calibrated detector table. This checks the limiting formula, without a new measurement.

~~~python
import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.band import (
    orientation as o,
)

v = o.decode(o.calibration()[0][30])[0]
s, z, a = v @ v[0], 0.5, 0.5  # E = 1
C = np.array([s**0, 3 * s, 5 * (3 * s * s - 1) / 2]) @ np.exp(-1j * z * s) / 12
u, w = np.polynomial.legendre.leggauss(48)
u = u[:, None]
phi = np.arange(60) * np.pi / 30
d = (
    sum(
        np.cos(a * np.sqrt(1 - u * u) * np.cos(phi - j * np.pi / 3)) - 1
        for j in range(6)
    )
    * 2
    / (3 * a * a)
)
even = C[0] + C[2] * (1 + 1.5 * d)


def error(value):
    return np.sqrt(w @ (abs(value - np.exp(-1j * z * u)) ** 2).mean(axis=1) / 2)


print(error(even + u * C[1]), error(even), error(even - u * C[1]))
~~~
