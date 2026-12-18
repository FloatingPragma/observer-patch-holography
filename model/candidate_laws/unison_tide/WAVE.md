# The wave transfer on a Tide window

**2a · Conditional transfer theorem.** On a patch near the centre of a parent face, Tide's homogeneous kick, drift and kick converge to the minimally coupled massless scalar equation
\[
 \partial_t(d^{-1}\partial_t\phi)=\nabla\!\cdot(d\nabla\phi)
 \qquad\text{on } g=-d(y)^2dt^2+dy_1^2+dy_2^2 .
\]
The two spatial coordinates are rescaled tangent lengths. Time here is a specified conversion of matched active writes. The lapse is the smooth limit of the supplied exposure on that window. The conclusion holds for smooth compactly supported initial data and for the adjoint of a smooth momentum test. The theorem gives a local speed \(d(y)\) and a stable response over any fixed rescaled duration. It does not impose conformal curvature coupling.

The [Tide rule](law.py) uses [Action's kinetic and edge coefficients](../unison_dwell/action.py), [Arc's fixed pin](../unison/round_screen/law.py) and the [round chart](../unison/round_screen/geometry.py). The pin stiffness stays independent of exposure. Two receivers who agree on the initial loads, contacts, chart and origin write labels can compute the same coefficients. The homogeneous transfer is the linear part of that specified evolution with additive inputs removed. It can describe the difference between two solutions with identical additive inputs and identical coefficients. No physical pair of records is assumed. This theorem alone gives neither the probability law of reports at the window opening nor an experimental identification of the response. Tide is a candidate. Unison Arc remains the reference and the final law is open.

## Scale and regularity assumptions

Let \(n=2^L\), \(r\to\infty\), \(r^2=o(n)\), \(h=1/3\), \(c_0=\sqrt{3/2}\). Use the [centroid convention](../unison_dwell/PATCH.md#an-operational-flat-comparison) with \(b=1/\sqrt5\),
\[
 R=n\sqrt{5\sqrt3/(4\pi)},\qquad
 \ell=\frac Rn\frac{\sqrt{2-2b}}{\sqrt{(1+2b)/3}},\qquad
 A_*=\frac{\sqrt3}{2}\ell^2,\qquad m=\frac{c_0}{2R}.
\]
Take the nearest corner to the centroid, with a fixed tie rule, as the origin of an affine triangular lattice of side \(\ell\). A lattice location \(X_i\) represents \(y_i=X_i/r\). Write \(j+1\) uses the exposure computed after \(j\) heat averages. Choose \(j_0=\lfloor r^2\rfloor+O(1)\) so this indexing includes a window beginning at write \(\lfloor r^2\rfloor\). Let
\[
 \delta=c_0h/r,\qquad t_k=k\delta,\qquad
 d_{k,i}=\operatorname{expit}(-\sqrt{j_0+k+1}\,u_{j_0+k,i}),
 \quad D_k=\operatorname{diag}(d_{k,i}).
\]
The argument assumes the required active writes exist. Fix a duration \(T\) and take \(0\le k\le\lceil T/\delta\rceil\). Over this window heat time \((j_0+k)/r^2\) differs from one by \(O_T(r^{-1})\).

On a fixed spatial ball containing the supports and cones below, assume a smooth limiting function \(0<d\le1\). Let \(e_{k,i}=d_{k,i}-d(y_i)\). The precise assumptions needed are
\[
 \epsilon_r=\sup_{k,i}|e_{k,i}|+
      r\sup_{k,i\sim l}|e_{k,i}-e_{k,l}|\longrightarrow0,
 \qquad
 \sum_k\sup_i |d_{k+1,i}-d_{k,i}|\le C_T .
\]
The sum uses successive available entries of this window. Local uniform convergence with one spatial derivative to a smooth heat envelope at time one and a bounded first derivative in heat time suffice. Indeed the first condition follows by the mean value theorem and the second sum is then \(O_T(1/r)\). The deterministic proof applies on every realization satisfying these conditions. A distributional limit of the envelopes needs a separate coupling or continuous mapping argument.

Take the ball large enough to contain the initial data's support enlarged by \(2\ell(\lceil T/\delta\rceil+2)/r+T+1\), uniformly for large r. A full lattice step reaches at most two edges farther. The limiting system
\[
 \partial_t\phi=d\pi,\qquad \partial_t\pi=\nabla\cdot(d\nabla\phi)
\]
has speed at most one. In fact the equations for \((\pi,\nabla\phi)\) are symmetric hyperbolic with normal principal speeds \(0,\pm d\). Smooth data give a smooth solution, with the usual finite propagation bound also following from the flux of \(d(\pi^2+|\nabla\phi|^2)/2\). The ball stays within the parent face. Extend the smooth coefficient to a positive constant outside a collar, and set lattice shares to one beyond the large ball for the stability estimate. These extensions never reach the tests. There is a common lower bound \(a>0\) on the extended lattice shares for sufficiently large r, by compactness. The constants below may depend on that bound.

## Exact scaled update

Let \(A_i\) be the chart's lumped area, \(w_{il}\) its undirected edge weight, and \(Gx\) the edge differences of \(x_i/\sqrt{A_i}\) multiplied by \(\sqrt{w_{il}}\). The coherent kick matrix in the original coordinates is
\[
 K_k=G^T\operatorname{diag}((d_{k,i}+d_{k,l})/2)G+m^2 I.
\]
Use \(\phi_i=x_i/\sqrt{A_i}\) and \(\pi_i=(r/c_0)p_i/\sqrt{A_i}\). Define
\[
 (L_k f)_i=\frac{r^2}{c_0^2}
 \left[\frac{1}{A_i}\sum_{l\sim i}w_{il}
 \frac{d_{k,i}+d_{k,l}}2(f_i-f_l)+m^2 f_i\right].
\]
In these coordinates the homogeneous step is exactly
\[
 \pi_* = \pi-\tfrac\delta2 L_k\phi,\qquad
 \phi'=\phi+\delta D_k\pi_*,\qquad
 \pi'=\pi_*-\tfrac\delta2 L_k\phi' .
\]
Use inner product \(\langle f,g\rangle_r=\alpha_r^2\sum_i A_i f_i g_i\), \(\alpha_r=\sqrt{A_*}/(r\ell)\). This converges to the plane integral on smooth samples since \(A_i\to\ell^2\). Denote the induced norm by \(\|\cdot\|_r\) and the quadratic form by \(L_k[f]=\langle f,L_k f\rangle_r\). Each \(L_k\) is positive and self-adjoint in this inner product. Let \(L_{\rm full}\) use all shares one. Then \(aL_{\rm full}\preceq L_k\preceq L_{\rm full}\).

## Stability for the changing sequence

The [uniform chart bound](../unison_dwell/COUNTER_BOUND.md#a-uniform-chart-estimate) gives \(\Gamma=\max_i\sum_{l\sim i}w_{il}/A_i<12.471\). The squared difference inequality gives
\[
 \delta^2\|L_k\|\le h^2(2\Gamma+m^2)<2.84<4.
\]
For one frozen step direct multiplication preserves
\[
 E_k(\phi,\pi)=\langle\pi,D_k\pi\rangle_r+
 L_k[\phi]-\frac{\delta^2}{4}\langle L_k\phi,D_k L_k\phi\rangle_r .
\]
Equivalently transform \((\phi,\pi)\) to \((D_k^{-1/2}\phi,D_k^{1/2}\pi)\) and diagonalize \(D_k^{1/2}L_kD_k^{1/2}\) for that single step. The negative term costs at most \(2.84/4\) of the stiffness form. Thus \(E_k\) is uniformly equivalent to \(\|\pi\|_r^2+L_{\rm full}[\phi]\).

Write \(\eta_k=\sup_i|d_{k+1,i}-d_{k,i}|\) and \(\Delta L=L_{k+1}-L_k\). The pin cancels in the difference. Linearity of the edge weights and Cauchy–Schwarz give
\[
 |\langle v,\Delta L f\rangle_r|\le\eta_k
 \sqrt{L_{\rm full}[v]L_{\rm full}[f]},\qquad
 \delta\|\Delta L f\|_r\le\sqrt{2.84}\,\eta_k\sqrt{L_{\rm full}[f]} .
\]
The second bound follows by duality. The same bound with factor one in place of \(\eta_k\) applies to \(\delta\|L_k f\|_r\). Expanding the change of the negative term one factor at a time now yields \(|E_{k+1}-E_k|\le C\eta_k E_k\) on any fixed pair. Also \(\|\pi_*\|_r\le C\sqrt{E_k}\), so one step changes displacement by at most \(C\delta\sqrt{E_k}\). Add \(\|\phi\|_r^2\) to the energy. Its growth factor over any subwindow is at most \(\exp(C\sum_k(\eta_k+\delta))\). Consequently all products, also in reverse with negative steps, are uniformly bounded in
\[
 \|(f,g)\|_{\mathcal H_r}^2=\|f\|_r^2+L_{\rm full}[f]+\|g\|_r^2 .
\]
This proof uses bounded variation over the selected window. Frozen stability alone would be insufficient for arbitrary switching.

## Consistency and accumulated error

Write \(I_r f=(f(y_i))_i\), continued by zero for compact supports. For any smooth such f in the working ball,
\[
 \|L_k I_r f-I_r[-\nabla\cdot(d\nabla f)]\|_r
 \le C_f\,b_r,\qquad b_r=r^{-1}+r^2/n+\epsilon_r .
\]
Here are the errors separately.

* In the \(O(r)\)-hop ball the chart has \(A_i=\ell^2+O(r/n)\), \(w_{il}=1+O(r/n)\). The radial projection has a scalar tangent derivative at the centroid, a bounded second derivative in parent coordinates and uniformly nondegenerate limiting triangles. Applying its derivative estimate to each edge gives the stated bounds by smoothness of the area and cotangent formulas. Even taking absolute values before cancelling opposite edges costs only \(O(r^2/n)\), since \(|f_i-f_l|=O(r^{-1})\). The pin costs \(O(r^2/n^2)\).
* On the affine lattice replace \(d_{k,i}\) by \(d(y_i)\). The part with coefficient \(e_{k,i}\) multiplies a centred second difference. The remaining edge coefficient is \((e_{k,l}-e_{k,i})/2\). Both contributions after scaling are \(O(\epsilon_r)\).
* For the three length-\(\ell\) lattice directions \(v\) at angles \(0,\pi/3,2\pi/3\), each opposite pair contributes \(-d\partial_v^2f-(\partial_v d)\partial_v f+O(1/r)\) after multiplying by \(r^2\). Since \(\sum_v vv^T=c_0^2\ell^2 I\), division by \(c_0^2\ell^2\) gives the claimed operator. The pointwise bounds imply the norm estimate on a fixed support.

Start a single step at exact samples of the smooth solution at \(t_k\). The half momentum differs from the exact midpoint sample by \(O(\delta b_r)\) in \(\|\cdot\|_r\), by the stiffness estimate and Taylor's formula. Its effect on the displacement error in \(\mathcal H_r\) is still \(O(\delta b_r)\) because \(\delta\sqrt{\|L_{\rm full}\|}\) is bounded. For the remaining drift use midpoint quadrature on \(d\pi\). Its smooth error is \(O(\delta^3)\) including one spatial derivative. Replacing d by \(D_k\) adds \(O(\delta\epsilon_r)\) in the displacement norm by the edge difference assumption. In the final half kick, the displacement error contributes at most its stiffness seminorm times a constant since \(\delta\|L_k f\|_r\le C\sqrt{L_{\rm full}[f]}\). Consistency at the exact endpoint and the half-step Taylor error again cost \(O(\delta b_r)\).

Summing these local errors with the product bound, for initial discrepancy \(e_0\) in \(\mathcal H_r\) we obtain
\[
 \boxed{\quad\max_{0\le k\delta\le T}
 \|(\phi_k,\pi_k)-(I_r\phi(t_k),I_r\pi(t_k))\|_{\mathcal H_r}
 \le C_T(e_0+b_r).\quad}
\]
Here the initial discrepancy is measured on the extended calculation, for instance for compactly supported sampled data. The same bound holds in the momentum norm for \(\pi_*\) at the corresponding midpoints. This proves convergence over \(O(r)\) writes starting at age \(O(r^2)\). It supplies no stability estimate for the entire preceding evolution.

## A backward test for the rate transfer

Let F be the product through a chosen middle momentum, ending just after its first half kick. Each shear is symplectic for the weighted pairing above. If \(Q=F^{-1}\), the adjoint of the lower block row of F on f is \((-Q_{21}f,Q_{11}f)\). For a smooth compactly supported f, start the inverse at \((I_r f,0)\). Its initial inverse half kick changes momentum by \(O(\delta)\) by consistency. The remaining inverse full steps obey the same estimate as above. Thus \(Q_{11}I_r f\) and \(Q_{21}I_r f\) converge to the sampled displacement and momentum obtained by evolving \((f,0)\) backward for the chosen rescaled time. The half-write offset is immaterial in this limit.

For clarity let \(J_r v=\alpha_r\sqrt A\,v\) componentwise. In the original coordinates this gives the exact Euclidean pairing
\[
 (J_r I_r f)^T p_*=
 -(c_0/r)(J_r Q_{21}I_r f)^T x_{\rm in}
 +(J_r Q_{11}I_r f)^T p_{\rm in}.
\]
The coefficient of initial displacement has norm \(O(1/r)\). The coefficient of initial momentum has bounded norm and its edge gradient under G has norm \(O(1/r)\) by the stiffness bound. These statements describe transfer coefficients. Large or correlated window inputs, signed load impulses and meter noise require their own analysis before inferring any recorded covariance or ordered field correlation.
