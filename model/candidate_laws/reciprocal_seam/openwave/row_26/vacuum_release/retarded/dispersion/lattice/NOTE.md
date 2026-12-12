# From the electric pilot to a stationary phase

The [causal pilot](../../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel) gives an exact lattice transfer function. Two separated observers can reconstruct it by weighting real readings, without evolving in imaginary time. For a specified weak coupling of their isolated quantum lines it predicts a connected phase per comparison. **The finite step needs a second contour.** A direct quantum calculation resolves its contribution. A separate test resolves an additional transition that can reverse a signed comparison even when its contribution to either price is small.

## Records and continuation

Let A write a unit electric impulse on an oriented contact, B record the signed electric pilot at its contact and both index the readings by paired c3 appointments. Put $h=1/3$, $\kappa=18$. With $C$ the edge by face incidence, $H=C^TC$ and $B_0=0$, c2 advances $B'=B-hC^TE$, $E'=E+hCB'$. Here $B$ in the recurrence denotes flux. Take the first difference in lag of the imaginary part of the earlier retarded kernel and multiply by $6\kappa$ to recover the same signed sequence. In particular $E_1=(I-h^2CC^T)E_0$. The second difference is $-h^2CC^TE_n$. Consequently for $r=\pm e^{-\xi}$, $\xi>0$,

$$
 (1-r)\sum_{n\ge0}r^n E_n=T(s)E_0,\qquad
 T(s)=I-C(H+s/h^2)^{-1}C^T,\qquad
 s_+=4\sinh^2(\xi/2),\quad s_-=-4\cosh^2(\xi/2).
$$

Here $s=(1-r)^2/r$. This includes the longitudinal part. At $s=0$ take the inverse on nonconstant faces. The periodic regulator retains the two constant electric directions in the stationary response. Their local contribution falls as the inverse number of faces. The plane limit precedes the distance limit. [Tests](test_lattice.py) advance 250 real lags for both signs and check the Green function separately against the two-dimensional Fourier sum.

Use the [isolated 90-word band](../../clock_pair/shield/band/NOTE.md) and [local line calibration](../../../../../row_27/phase_source/stationary/medium/autonomous/NOTE.md) at both stations. Its three uniform sectors have diagonal $(17,16,17)$ and adjacent matrix elements $-F/2$, with $F=0.960514178$. Write $s_0=\sqrt{1+2F^2}$, $X=(1+s_0)/2$, $a=(1-1/s_0)/2$. For supplied exposure $g$ per appointment the gaps from the ground line are $\delta=gX$ and $gs_0$. In sector order $0,1,2$, assign the directed changes $D=(|2\rangle\langle2|,-|0\rangle\langle0|)$ to contacts $(0,1),(2,3)$ respectively. Subtract each ground mean. These dual edges $u,v$ are parallel, the second translated by the next unit direction of the triangular chart. The two transition columns of the centred write divided by charge $q=4$ are, up to signs,

$$
 P_1=\sqrt a\,(u+v)/2,\qquad P_2=\sqrt{a(1-a)}\,(u-v)/2 .
$$

Both are needed at finite separation. For the 36 orientation pairs rotate each entire footprint by multiples of sixty degrees about its own original face. Face origins differ by $R$ pitches along the second lattice vector.

**Additional hypothesis.** Connect the two calibrated blocks to the transverse blank by the electric shear with write $S=q\sum_{j=A,B} t_j(u_j D_{j1}+v_j D_{j2})$. Its additional kick before the free step is

$$
 \exp[-ih(2E_T^T S+S^TS)/(2\kappa)] .
$$

A sector change carries its electric write in these coordinates. The whole square includes the static longitudinal price. The predicted comparison is the $t_A^2t_B^2$ coefficient of the ground branch phase price, in radians per paired appointment, after subtracting both separate prices. The unitary convention is $e^{-i\,\mathrm{price}}$. This is a weak continuation of independently calibrated lines. The separate $t_j$ and centring are calculation devices. We have no demonstration of a native fractional charge knob, preparation of this coupled branch, or equivalence at unit coupling. In particular the isolated $F$ already includes local dressing. Reapplying the field at finite strength could count it twice. Permanent charge interactions and exits from the isolated component are excluded.

## Why the second contour enters

Only two insertions of each centred station occur in this coefficient. Thus its ground correlations can be replaced by oscillator lines with identical two-point functions, including coincident slots. Connected terms with a single insertion at either station vanish. For one field eigenvalue $\lambda>0$ the angle is $\theta=2\arcsin(h\sqrt\lambda/2)$, $\Omega=\sin\theta/h$. In normalized canonical coordinates the electric observable is $\sqrt\kappa\,x$ and the free map is $p'=p-hx$, $x'=x+h\lambda p'$. Its invariant c5 electric variance is $\kappa\lambda/(2\Omega)$ at the first shear. This follows from the upper right matrix element $h\lambda$ divided by $2\sin\theta$.

A material oscillator rotated by $d$ each slot, with coordinate $(b+b^\dagger)/\sqrt2$, receives the derivative of the same kick. Eliminating its momentum gives response $V_d(s)=2\sin d/(s+4\sin^2(d/2))$ for $b+b^\dagger$. Eliminating the field gives $T(s)$ above. In detail the material determinant after the free factors are removed is
$\det[I+G V(s) P_t^T T(s)P_t]$,
where $G=hq^2/\kappa$, $V$ is diagonal in lines and $P_t=(t_A P_A,t_B P_B)$. The two factors $\sqrt2$ at the material vertices account for the numerator 2. Expanding its logarithm gives the mixed coefficient $-G^2 J(s)$, where

$$
 J(s)=\sum_{i,j} V_{d_{Ai}}(s)V_{d_{Bj}}(s)(P_{Ai}^TT(s)P_{Bj})^2 .
$$

For each stable angle $0<\omega<\pi$, the integral over $\xi>0$ of
$\partial_\omega\log[(\cosh\xi-\cos\omega)/(\cosh\xi+\cos\omega)]$
is $(\pi-\omega)+\omega=\pi$. Substitution of $\tanh(\xi/2)$ verifies both terms. Hence the change of half the sum of the positive oscillator angles gives the connected price

$$
 U_{22}=-\frac{G^2}{2\pi}\int_0^\infty[J(s_+)-J(s_-)]\,d\xi .
$$

For a finite regulator the undriven nonzero angles are interior and small couplings stay stable by symmetrizing the second-difference matrix with the positive free momentum-to-coordinate coefficients. This uses only the local continuation from zero. There is no global minimum of a phase modulo a turn. Since $\|H\|\le9$ and $|s_-|/h^2\ge36$, the Neumann expansion of the second Green function loses at least a factor $1/4$ per minimum separating lattice step, up to endpoint factors.

[Direct check](floquet.py) · [Phase readings](floquet.json). On a period-four fixture use the three actual sector levels at each end and all 15 nonconstant modes. Compute the ground eigenvalue series of the kicked unitary through order four by recursion and take its logarithm. A returning fourth-order path has at most two simultaneous field quanta. All retained excited phases stay strictly between zero and one turn. At gap 0.9 the connected price is $-1.7509392582\,10^{-6}$. The positive contour alone gives $-1.7512253164\,10^{-6}$. Subtracting the edge term $-2.8605821362\,10^{-10}$ recovers the direct result. At all three gaps the absolute difference is below $2\,10^{-15}$. This small fixture tests the mathematics of the coupling, without fitting two complete inventories on four pitches.

## Ordinary pairs

On the regular plane $\lambda(k)\sim\gamma |k|^2$, $\gamma=3/2$, $c=h\sqrt\gamma$ and $L=(\sqrt3/2)/(2\pi\gamma)$. Taking two spatial derivatives of the low-frequency Green function $L K_0(y)$, $y=\xi R/c$, gives the separated unit-edge tensor

$$
 \frac{L}{R^2}[(y^2K_0+2yK_1)NN^T-yK_1 I].
$$

The mean square after removing $L/R^2$ is
$B(y)=[(y^2K_0+yK_1)^2+(yK_1)^2]/4$. The middle line survives the point limit. For equal low gaps use $V\sim2\delta/(\delta^2+\xi^2)$. With $z=\delta R/c$, $B(0)=1/2$ and $I=\int_0^\infty B(y)dy=171\pi^2/2048$, the leading mean magnitude is

$$
 -U_{22}\sim(GaL)^2
 \begin{cases}
 1/(4\delta R^4),&z\ll1,\\
 2cI/(\pi\delta^2 R^5),&z\gg1 .
 \end{cases}
$$

For a fixed finite angle in the far formula replace $2/\delta$ in the susceptibility by $\cot(\delta/2)$. These limits give gradients of orders five and six at fixed gap. [Lattice calculation](lattice.py) · [Readings](readings.json). At period 2048 the ratios of the full magnitude to the continuum integral for $z=0.08,1,6$ are 1.133, 1.145, 1.175 at eight pitches and 1.00184, 1.00201, 1.00242 at 64. At fixed $g=0.02$ the effective powers for range doublings from 8, 16 and 32 are 4.31, 4.40 and 4.63. Individual orientations differ. These are price differences between fixtures, without a release rule.

## A second transition can undo a signed cancellation

[Moment test](moments.py) · [Readings](moments.json) · [Original comparison](../DESIGN.md). For source and receiver gaps $p\delta,b\delta$ the point integral, after removing the common factor $(GaL)^2/(2\pi c R^3)$ from the magnitude, is

$$
 \int_0^\infty\frac{4pbz^2 B(y)}{(p^2z^2+y^2)(b^2z^2+y^2)}dy
 =\frac{\pi}{z(p+b)}-\frac{\pi pbz}{2(p+b)}+\frac{\pi^2 pbz^2}4+o(z^2).
$$

Subtract $1/2-y^2/4$ from $B$. The remainder divided by $y^4$ is integrable at both ends, so the last coefficient follows by dominated convergence. Its integral is $\pi^2/16$. Indeed integration by parts gives one sixth the integral of $K_0^2+y K_1K_0$, hence one quarter the integral of $K_0^2$. The latter integral is $\pi^2/4$, also obtained by integrating the product of two exponential representations of $K_0$.

For $p=(1/2,1,2,4)$ and $w=(-5,14,-14,5)/19$, both lower terms cancel at $b=1,2$. The last term is proportional to $1/R$ in the price. The receipt divides signed results by this leading prediction with $p$ replaced by $w\cdot p$. At $R=16$, $z=0.005$, period 4096, the middle line alone gives ratios 0.725 and 0.735. Including both lines gives **−114.27 and −11.38**. The two mixed transitions have different denominators. This effect persists at period 8192 with higher quadrature order.

A follow-up after this failure keeps both lines. Put $\rho=s_0/X$, $p=2^j$ for $-3\le j\le4$. Choose the coefficients as the residues at $-p$ of

$$
 -\frac{\prod_{b=1,2}\prod_{r=1,\rho,1/\rho}(x-br)}{\prod_p(x+p)}
$$

and normalize the positive entries to sum to one. The negative entries sum to minus one by decay at infinity. The six zeros imply $\sum w_p/(p+br)=0$ and therefore $\sum w_p p/(p+br)=0$. This cancels the first two **point expansion** terms for every line pair separately and removes their continuum static denominators even with distinct spatial weights. It does not remove all finite-step and finite-footprint errors. No range readings enter the weights. At the same settings the extended point comparison gives 0.4953 and 0.4957. The full lattice gives 0.4844 and 0.4920. The mismatched receiver $b=3$ gives −17.51. Doubling the period and raising quadrature from 24 to 32 changes the extended ratios by less than 0.00002 there. Convergence can be slower at larger fractions of the period.

Thus the line subtraction is highly selective. It compares different supplied exposure schedules, and the unsubtracted magnitudes can be millions of times the residual. No mass calibration, free acceleration, universal coupling or resolution of that small contrast by a physical apparatus follows from the phase calculation.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.lattice
for j in lattice floquet moments; do python3 -B -W error -m "$p.$j" --verify; done
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
