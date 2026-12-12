# Can a current predict the entropy change at a later age?

**Yes in the radial wave limit.** On the finite chart the neighbours can already predict exactly how a corrected second moment of the travelling pulse changes. The correction matters. After one comparison the ordinary centred work moment goes down, while the moment inferred from either disk goes up. Including the magnetic readings gives the right sign. At period 384 the smooth disk's two entropy estimates lie 3.1–4.0% above the prediction. A one-face pulse misses much more.

[Current replay](transport.py) · [Measurements and discrepancies](readings.json) · [Checks](test_transport_moment.py) · [Lean algebra](Moment.lean) · [Two-disk measurement](../NOTE.md)

## Compare one launch at two ages

Keep the same free circulation, either sign equally likely when occupied, and the same blank as in the [causal test](../NOTE.md). Prepare copies with the age counted from the launch on the paired c3 readings. Compare age zero and age $n$ before any displaced signal reaches the annulus. The source injects no additional work between these readings. No holding impulse is needed. A travelling pulse can still carry stress.

The face observers read flux $B$ and compare electric differences $e_{ij}=z_j-z_i$ across neighbouring faces. Use raw units with $h=1/3$ and $\kappa=18$. Write $H$ for the triangular graph Laplacian and $B'=B-Hz/3$, $z'=z+B'/3$ for one comparison. Start at $B_0=0$. The following are quadratic excesses over a matched blank per unit occupancy. Measure squares or symmetrically ordered products on fresh copies. The c5 blank covariance is the same on each arm, so these excesses equal the products of the displacements. Multiplying unconditioned means would give zero. A common field gradient is removed in the signed comparison.

Use the [local conservation identity](../../held/stress/NOTE.md) at **every** age. The work and oriented outward current are

$$
 w_i=\frac{B_i B'_i+\tfrac12\sum_{j\sim i}e_{ij}^2}{108},
 \qquad F_{ij}=-\frac{(B'_i+B'_j)(e_{ij}+e'_{ij})}{648}.
$$

They obey $w'_i-w_i=-\sum_j F_{ij}$. The current is the seam momentum projected along the seam, averaged over its two electric readings and multiplied by $c^2=1/6$. Thus for $X_i=|x_i|^2$ in blank face pitches,

$$
 I_n=\sum_i X_i w_i(n),\qquad
 I_{n+1}-I_n=\sum_{\{i,j\}}(X_j-X_i)F_{ij}(n).
$$

Count each edge once. The replay computes the change by adding the measured currents, then checks against direct face sums. It does not use disk entropy to choose a work coefficient.

## A positive flux term with a fixed normalization

Let $U_0=0$, $U_{n+1}=U_n-z_n/3$. Then $H U_n=B_n$. Only differences of $U_n$ will enter. They can be reconstructed from the electric history, or the quadratic term below can be read at one age by applying the calibrated inverse on nonconstant modes to the fluxes. This latter implementation needs no simultaneous measurement of incompatible past records. With compact support and a spare pitch all displaced fluxes are internal. The inverse is a calculation on the supplied blank chart. It does not assert a local gravitational potential.

On a wave of spatial wave number $k$, write $\lambda$ for the symbol of $H$, $T=|\nabla_k\lambda|^2$ in physical pitch axes and $\theta=2\arcsin(\sqrt\lambda/6)$. Set

$$
 v^2=|\nabla_k\theta|^2=\frac{T}{36\lambda(1-\lambda/36)},\qquad
 L=H(1-3v^2).
$$

Here $L$ denotes multiplication in Fourier modes, zero on the constant mode. The [propagation speed calibration](../../held/stress/NOTE.md) uses the same current. Define

$$
 J_n=\frac{I_n+I_{n-1}}2+
 \frac{1}{36}U_n^T L(I-H/18)U_n,\qquad I_{-1}=I_0 .
$$

The second term is nonnegative since $0\le v^2\le1/6$ and $0\le\lambda\le9$. For any compact electric launch before the unfolded stencil wraps, including a nonradial one, the exact finite identity is

$$
 \boxed{J_n-J_0=n^2\sum_k W_k v_k^2,\qquad W_k=\lambda_k|\widehat z_0(k)|^2/108.}
$$

The Fourier transform is unitary. The left side is read from the intervening currents and the magnetic comparisons. The right side uses the initial work and an independent wave calibration. There is no fitted length or time factor.

### Derivation from the signed currents

Let $X$ multiply by the squared radius and $D=[X,H]$. At each face

$$
 \sum_j (X_j-X_i)(z_j-z_i)=(Dz)_i-6z_i .
$$

Consequently adding $B_n^TU_{n+1}/36$ to $I_n$ cancels the second term on the right in the moment difference. Indeed
$B_{n+1}^TU_{n+2}-B_n^TU_{n+1}=-B_{n+1}^T(z_n+z_{n+1})/3$.
For $A_n=I_n+B_n^TU_{n+1}/36$ this gives

$$
 A_{n+1}-A_n=-B_{n+1}^T D(z_n+z_{n+1})/648,
 \qquad
 A_{n+1}-2A_n+A_{n-1}=z_n^THDz_n/972 .
$$

The second equation uses skew symmetry of $D$ and the two free updates. The symmetric part of $HD$ is $[H,[X,H]]/2$. It has symbol $T$. On the unfolded patch, transform $X$ to $-\Delta_k$ and expand the two commutators. Only $|\nabla_k\lambda|^2$ survives. This is a finite stencil identity, valid on the periodic regulator where the participating stencils avoid the coordinate seam. The tests check it in integer arithmetic on asymmetric patterns.

For one real mode put $s=\cos\theta$, $u=U_n$, $v=U_{n+1}$ in this paragraph alone, and $f=z_0$. The recurrence gives $U_{n-1}=2su-v$, $U_{n+2}=2sv-u$ and preserves $u^2+v^2-2suv=f^2/9$. The second difference of $U_n U_{n+1}$ therefore equals $2[(1+s)z_n^2-f^2]/9$. Subtract from $A_n$ the sum of these products weighted by $T/[432(1-\lambda/36)]$. This cancels the entire time-dependent term in the second difference. The result is

$$
 Y_n= I_n+U_n^T L U_{n+1}/36,\qquad
 Y_{n+1}-2Y_n+Y_{n-1}=2\sum W_k v_k^2 .
$$

The argument applies to both real and imaginary parts. The inverse launch has $z_{-1}=z_0$, $B_0=0$, so $Y_{-1}=Y_0=I_0$. It follows that $Y_n-Y_0=n(n+1)\sum W_k v_k^2$. Averaging $Y_n$ and $Y_{n-1}$ gives $J_n$ and the square law. [Lean](Moment.lean) verifies the scalar cancellations, recurrence and averaging. The local-current and Fourier identities are the analytic inputs.

### How large is the change at finite pitch?

For axial phases $u,v$ let $a,b,d$ be the squared half-angle sines of $u,v,u-v$. Then $\lambda=4(a+b+d)$ and $T=6\lambda-3\lambda^2/4+16abd$. Expand the sine differences using $2(a^2+b^2+d^2)=(a+b+d)^2-4abd$. Since $1728abd\le\lambda^3$ and $0\le\lambda\le9$, the fractional loss $1-6v^2$ on nonconstant modes lies between $7\lambda/72$ and $7\lambda/54$. Thus with $W=\sum W_k$ and the local roughness $Q=\|Hz_0\|^2/(z_0^THz_0)$,

$$
 \frac{7Q}{72}\le 1-\frac{J_n-J_0}{c^2 n^2 W}\le \frac{7Q}{54}\quad(n>0).
$$

Smoothing a fixed compact profile over width $s$ gives $Q=O(s^{-2})$ by central differences. The local stress prediction therefore approaches $c^2 n^2 W$. At long wavelengths $L\sim H/2$ and $H\sim -(3/2)\nabla^2$. The correction becomes the inverse-Laplacian magnetic moment, with the coefficient of the magnetic energy times $(-\nabla^2)^{-1}$. In the continuum normalization where magnetic work is $\int\Pi^2/2$, this is $\int\Pi(-\nabla^2)^{-1}\Pi/2$. For radial zero-total flux, integration of the radial Poisson equation gives $\int Q_r^2\,dr/(4\pi r)$, precisely the [additional Maxwell term](../../NOTE.md#a-prediction-at-three-times). This identifies the limiting change for that radial channel. It supplies no general convergence theorem for sharp finite entropies.

### One comparison suffices to determine the sign

The observers need no inverse calculation for a useful bound. On the same symbol range put $r=1-6v^2$. The preceding inequalities give
$$
 15/16\le (1+r)(1-\lambda/18)\le25/21 .
$$
For the lower bound use the smaller endpoint value of the concave quadratic obtained with $r=7\lambda/72$. For the upper bound maximize the quadratic with $r=7\lambda/54$. Thus the correction lies between $15/16$ and $25/21$ times $\|C U_n\|^2/72$, where $C U_n$ is the accumulated seam difference. At the first step this last quantity is exactly $W/6$, measured on the launch itself. The other term is half the observed change of the work moment from the first currents. A common time or momentum fit across different wavelengths is unnecessary.

Using just this bound the single tour gives $0.0004501\le J_1-J_0\le0.0027925$. The smooth disk gives $0.135864\le J_1-J_0\le0.178580$. Both intervals force an increase even though the centred change alone is negative. The code checks the bound also at later ages using the stored stream templates. Reading a product of electric measurements at different ages on a single unperturbed copy would require an additional protocol.

## Compare the two independent disk measurements

Only after the transport calculation, read the [entropy slopes](../readings.json). For each blank radius form $D_R=Rc[\sigma_R(0)-\sigma_R(n)]/\pi$. In the radial wave limit this equals $J_n-J_0$, independently of radius. The table uses period 384, with nominal cuts 8 and 16.

| Launch | Age | Centred local change | Flux term | Sum from currents | Inner $D_a$ | Outer $D_b$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| One tour | 1 | −0.008230 | 0.010030 | 0.001800 | 0.002386 | 0.002462 |
| One tour | 6 | 0.057344 | 0.007438 | 0.064783 | 0.085189 | 0.088324 |
| Smooth | 1 | −0.022432 | 0.174925 | 0.152494 | 0.157272 | 0.158547 |
| Smooth | 2 | −0.016733 | 0.626707 | 0.609974 | 0.629011 | 0.634148 |

The extra term is needed even for the sign at the first step. The finite entropy changes are approximately quadratic, but the two cuts disagree. At age two on the smooth pulse their difference is 0.84% of the current prediction at period 384, versus 2.89% at 192. The one-face slopes exceed the current result by 31–37% at period 384. The separate [phase work](../../SUPPORT.md) would give 0.620698 for the smooth pulse at age two. It does not obey this local current identity.

## Can these observers infer a volume?

The measurement gives a spatial moment in **blank chart pitches squared times work**. It cannot by itself calibrate a proper three-volume. With both boundary areas and the intervening geometry unchanged, the fixed-volume balance would require one common product

$$
 \eta\Delta V=R[\sigma_R(n)-\sigma_R(0)]/2=-\pi D_R/(2c).
$$

At the smooth second step the current predicts **−2.347** in the wave identification. The two entropy readings require **−2.420** and **−2.440**. The difference is an error that a finite transfer would have to cover. The negative sign describes a change with age at fixed enclosed work. It does not determine the initial volume or its absolute mass coefficient.

There is also a direct control inside the cut. A signed free probe on either background follows the identical linear recurrence, including when it passes through the pulse. For the ideal one-step phase comparison of opposite unit loop kicks at one face, a displacement multiplies the blank complex signal by $\exp[i(B_{n+1}-B_n)/18]$ up to conjugation. Averaging the signs and blank gives $1-p+p\cos[(B_{n+1}-B_n)/18]$. Near zero occupancy this changes visibility but leaves the phase fixed. The [tests](test_transport_moment.py) resolve the visibility change. A coherent analyzer and the blank calibration are supplied.

If this free optical response and this phase define all local lengths and clock rates on the same slicing, they give zero change in proper volume. With flat optical lengths and an unknown conformal rate change $\delta\phi$ instead, the volume would change by $3\int\delta\phi\,dV_0$. A change entirely inside radius $a$ must then have $\eta\max|\delta\phi|\ge |\eta\Delta V|/(4\pi a^3)$. At the smooth second step the larger disk alone would require at least $0.0003586$. These are conditional comparisons on a proposed common geometry. The local chart does not establish the three-dimensional slicing or that the tested phase is a proper clock. The positive transport implication leaves this geometric calibration open.

From RER with NumPy and the earlier disk receipt, run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.moment
d="${p//.//}"
python3 -B -W error -m "$p.transport" --verify
python3 -B -m pytest -W error -q -p no:cacheprovider "$d"
f="$PWD/$d/Moment.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
