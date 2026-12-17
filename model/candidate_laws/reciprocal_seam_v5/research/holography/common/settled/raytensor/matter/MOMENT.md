# The scalar ray requires a varying initial expansion

**2b · Result.** On the full round three-sphere the sharp preparation forces a nonconstant trace of the canonical extrinsic curvature in the conformal construction below. Its leading term is $-7\epsilon^2(u\cdot x)/48$. The independent fair mixture permits zero trace. A local expansion comparison distinguishes these choices if the [physical clock and ruler](README.md) are adopted.

[Exact coefficients and quadrature](constraints.py) · [Moment and differential tests](test_constraints.py) · [Tilt comparisons](PAIRING.md)

## Ten constraints, including the four gradients

Use $y=(x,s)\in S^3$, $a=(u,0)$, $m=|u|^2$, $z=a\cdot y$, $c=(m-1)/7$, $F=s(z^2-c)$ and $P=2sz$. Absorb the scalar gain into $\epsilon$. For the [canonical action](README.md) take
$$
 \hat g_{\rm space}=w^4\gamma,\quad
 k=w^{-2}LW+\tau w^4\gamma/3,\quad
 \phi=\epsilon F,\qquad \hat n\phi=w^{-6}\epsilon P .
$$
Here $\gamma$ is round, $L$ is the trace-free symmetrized gradient with both terms summed, and $k$ is positive for expanding normal volume. With these conventions $\operatorname{div}k-d\tau=(\hat n\phi)d\phi$ becomes
$$
 \operatorname{div}_{\gamma}LW=\tfrac23 w^6 d\tau+\epsilon^2 P\,dF .
$$
Use an antipodally even positive $w$ and $\tau=b\cdot y$. Integration against each conformal Killing field annihilates the left side. Both forcing terms give zero against the six rotations by antipodal parity. With normalized round average and $Y_j=\nabla y_j$, the four gradient tests give
$$
 D_j=\langle P Y_j F\rangle,\qquad
 D=\frac{57m-8}{672}\,a,\qquad
 A=\langle w^6(I-yy^t)\rangle,\qquad
 b=-\tfrac32\epsilon^2 A^{-1}D.
$$
Indeed the tangent gradient is $(z^2-c)e_4+2sz a-s(3z^2-c)y$. Use $\langle s^2z^2\rangle=m/24$, $\langle s^2 z y\rangle=a/24$, $\langle s^2z^3 y\rangle=ma/64$. The first term drops out, leaving $(m/6-3m/32+c/12)a$. The Gram matrix is positive since $I-yy^t$ is a projection and no nonzero constant vector is normal everywhere.

Thus the projection equation is **exact** for given $w$. At $w=1$, $A=3I/4$. For $w=1+O(\epsilon^2)$ the trace starts with $\epsilon^2 t_2 z$, $t_2=(8-57m)/336$. No constant trace can absorb a nonzero $D$. Both $u=0$ and $m=8/57$ give $D=0$. The sharp $u=(3/5,4/5,0)$ gives $D=(7/160,7/120,0,0)$. Dropping the trace leaves residual norm $7/96$ per $\epsilon^2$. Reversing the trace sign doubles it. Reversing the initial velocity alone instead requires reversing the trace and $W$.

The same test extends to the [paired branch](NONLINEAR.md). Write $F=s(x^tSx-(\operatorname{tr}S-1)/7)$ for symmetric $S$ and $P=2s\,v\cdot x$. Then
$$
 D=\big((70Sv-(13\operatorname{tr}S+8)v)/672,\ 0\big).
$$
This follows by contracting $\langle s^2 x_i x_j x_k x_l\rangle$ with $v,S$. Its three delta pairings each have coefficient $1/192$. The [symbolic check](test_constraints.py) verifies all ten projections for independent entries. In particular a shared fair ray with $v=0$ has zero trace, even with the same $F$ as the sharp ray.

## Independent order-two solution

Assume the branch through $w=1,W=0$ and no free transverse trace-free curvature. With $w=1+\epsilon^2w_2+O(\epsilon^4)$ the Hamiltonian equation gives
$$
 -8(\Delta+3)w_2=P^2+|dF|^2-18F^2
 =(z^2-c)^2+s^2[-27z^4+(10m-2)z^2-19c^2].
$$
The right side is even and the scalar kernel is odd. The unique even answer follows by descending degree. On a degree $j$ homogeneous polynomial in $z,s$, use $\Delta=m\partial_z^2+\partial_s^2-j(j+2)$. For the sharp ray,
$$
 w_2=-1/1575-z^2/1050+s^2/525-z^4/840+s^2z^2/210-3s^2z^4/40 .
$$
For the fair mixture $w_2=(11-19s^2)/1960$. The [general coefficients](constraints.py) also give $W_2=A_1\nabla z+A_2\nabla s$ orthogonal to the ten fields. To check them use $\operatorname{div}L(A_1\nabla z)=(\Delta A_1)dz-3z\,dA_1+d\langle dA_1,dz\rangle/3$ and the same formula for $s$. Expanding the weighted Gram matrix gives
$$
 \tau=\epsilon^2 t_2 z\left[1-\epsilon^2(969m^2-3156m+1648)/94080\right]+O(\epsilon^6).
$$
The tests check polynomial identities for arbitrary $u$, all ten projections, and the divergence independently in eighteen parallel frames. These are compatibility and expansion checks. The [nonlinear construction](NONLINEAR.md) supplies the separate local existence and uniqueness argument in this ansatz. Its amplitude times $K$ equals $\epsilon$ here.

## 2a → 2b · One forecast from the recorded signs

Use the [same v5 fork 204](README.md), Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. H compares D and B activation reports from the [simulated follow-ups](../receipt.json). Take the rest spatial bank and six opposite second banks at pilot zero. In the independent-pair model $L_0=m$ and $L_{+i}-L_{-i}=15u_i/4$. Thus pilot 55 at $x=(7,7,-7)/16$ has $s^2=109/256$ and $z=7(\Delta L_1+\Delta L_2-\Delta L_3)/60$. The sharp contrasts give $0.9592<m\le1$ and $0.5927<z<0.6340$ under the calibrated sign model. The [paired estimator](pairing.py) at exponent 30 gives joint exception probability at most $8e^{-30}$ for two contrasts on both preparations. This reuses the counts and the assumed matching of frames.

At that same marked event compare the logarithmic volume rate of nearby normal markers per **observed** proper time, for opposite scalar amplitudes. In radius units the observed metric $e^{-\phi/2}\hat g$ gives
$$
 \theta_{\rm obs}=e^{\phi/4}(\tau-3\hat n\phi/4),\qquad
 [\epsilon^2]\theta_{\rm obs}=t_2 z-3FP/16 .
$$
The symmetric coefficient is between $-0.1338$ and $-0.1155$ on the sharp input. Omitting the trace gives $[-0.0413,-0.0332]$. The mixture interval $[-0.00097,0.00097]$ contains zero. These predictions are per squared scalar amplitude. For the proposed linear normalization $\epsilon=4\alpha\,t/7$ one multiplies by $(4\alpha/7)^2$ per squared intervention $t$, assuming that identification through second order. The simulation contains no measurement of these normal markers, their elapsed proper time or the extension to a complete three-sphere.

**An exact two-pilot test.** In the opposite-drive comparison of [NONLINEAR](NONLINEAR.md), write $r=\Lambda_+/\Lambda_-$ for the matched ruler ratio. The sum
$$
 Z(x)=\tfrac12(\sqrt r\,\Theta_++\Theta_-/\sqrt r)=\tau(x)
$$
cancels the unknown scalar velocity exactly. For the sharp ray the initial equations and orthogonality gauge are invariant under all spatial rotations fixing $u$. Reflection of $s$ reverses both scalar data and leaves the constraint sources unchanged. By local uniqueness $\tau$ respects both symmetries. Since it is linear in $(x,s)$, $Z$ must be proportional to $u\cdot x$ throughout the branch. For $u=(3/5,4/5,0)$, [pilots 54 and 55](../panel.py) have spatial triples $(7,-7,7)/16$ and $(7,7,-7)/16$. Thus **$Z_{55}=-7 Z_{54}$** for every sufficiently small drive. The two moments above ensure a nonzero signal on the sharp branch away from zero drive. This test needs the same matched rest slice, measuring direction and clock convention at both sites.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -Werror -m "$m.constraints"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_constraints"
~~~
