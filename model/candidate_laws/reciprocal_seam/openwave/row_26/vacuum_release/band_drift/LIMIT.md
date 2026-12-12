# Timing and two spatial scales

[Experiment](README.md) · [Static certificate](static.py) · [Packet](band.py) · [Smooth coefficients](smooth.py) · [Scalar proofs](Band.lean)

First fix the chart. The ordinary timing and a controlled return give different weak-exchange limits. Then examine the projected Hamiltonian on all-enrolled icosahedral refinements using [the mesh heat-kernel proof](../mesh_limit/LIMIT.md). There is no exchange of the limits. In particular the finite Level 4 bound on possible radiative leakage does not prove a vanishing relative error as the mesh grows.

## One field step between exchanges

The divergence constraint at tag address $i$ gives a minimum field with squared norm $\rho_i^\top L^+\rho_i$ for the owner Laplacian $L$. Its orthogonality to every circulation separates it from the radiation. Under the [c4 electric factor](../../../../SPEC.md#declared-construction) with zero extra linear term, the field step has phases up to one common phase

$$
 e^{-iv_i}\prod_j e^{-in_j\theta_j},
 \qquad v_i=\rho_i^\top L^+\rho_i/108,\quad
 \cos\theta_j=1-\lambda_j/18,\quad n_j\in\mathbb N .
$$

Here $108=2\kappa/(1/3)$. Every charge sector uses the same phase convention. The prescribed hop updates the charge dressing and displaces the radiative modes unitarily. Its vacuum amplitude is $F_e$. The hopping operator has norm at most $3/2$ by degree and the exchange coefficient $1/2$. The load term is also bounded.

### Why detuning blocks a weak hop

Write $V$ for the field step and $H$ for simultaneous dressed exchange. The interaction-picture generators are $V^{-j}HV^j$ for $N$ intervals of length $\tau/N$. At fixed $\tau$ the product converges strongly to

$$
 \exp(-i\tau\bar H),\qquad \bar H=\sum_z P_z H P_z ,
$$

where $P_z$ projects onto phase $z$ of $V$. On a phase eigenvector the mean over $m$ consecutive generators converges to the matching projection by geometric summation. The norm error is independent of the starting index. The uniform operator bound extends convergence to every vector and uniformly on compact sets. On blocks $m\to\infty$, $m/N\to0$ the linearized product error is $O((m/N)^2)$ in norm. Compare each block on the compact trajectory of the averaged evolution. The sum of errors tends to zero by unitarity, including any partial final block. The Fock space of this finite chart has a complete phase eigenbasis even when distinct phases accumulate.

Each $v_i$ is rational by grounding one observer and solving an integer system. The area-weighted stiffness has algebraic eigenvalues, hence each $e^{i\theta_j}$ is algebraic by its quadratic. Every finite product of the latter and their inverses is algebraic. By Hermite–Lindemann, $e^{ir}$ is transcendental for nonzero rational $r$. Thus $v_i-v_k\ne0$ excludes a shared phase between sectors $i,k$ **at every photon number**. The averaged exchange cannot move this tag. A longer time scaling for second-order processes is a different limit.

The transcendence step here also follows from Mathlib's polynomial approximation lemma **LindemannWeierstrass.exp_polynomial_approx**. Suppose $\sum_{j=0}^d c_j e^{ij a/b}=0$ with integer $a,b,c_j$ and $abc_0\ne0$. Apply the lemma to $\prod_{j=1}^d(b^2X^2+j^2a^2)$. For arbitrarily large primes $p$ it simultaneously approximates $n e^{ij a/b}$ by $p g(ij a/b)$ to $C^p/(p-1)!$ for $j\ge1$, with $p\nmid n$ and an integer polynomial $g$ of degree below $2dp$. Take real parts in the weighted sum, adding $nc_0$. Multiplying by $b^{2dp}$ gives an approximating integer congruent to $b^{2dp}nc_0\bmod p$, nonzero for sufficiently large $p$. Its absolute value tends to zero, a contradiction.

### Finite arithmetic

Ground 3583. Write $G$ for the inverse of the grounded Laplacian extended by zero at that ground. For the fixed compensators $b$ and tag charge $q$, the varying part of $108v_i$ is $q^2G_{ii}+2q(Gb)_i$. [The elimination](static.py) runs modulo the prime 15,485,863. Every pivot is invertible. Eliminate an entry $a$, row $v^\top$ and column $v$ by the Schur complement $S$. In reverse order the new inverse row off the diagonal is $-v^\top S^{-1}/a$, with diagonal $1/a+v^\top S^{-1}v/a^2$. Only entries on the clique of later neighbours are needed. The replay checks every created clique remains filled, bounds integer products and checks both right-hand sides in the original system. A nonzero modular difference proves a nonzero rational difference. All 15,344 differences are nonzero. The [independent determinant test](test_band.py) uses a different ground, order and the identity $\det(L+xx^\top)/\det L=1+x^\top L^{-1}x$ on grounded matrices at 10 and 57.

### A finite timing test

Let $\mu_j=9D_{ej}^2/36$ be the emitted occupation means in one hop $57\to10$ using the [signed mode row](../README.md#predicting-a-displacement-from-two-paths). Put $\Delta=v_{10}-v_{57}$. The sum over single-hop emission times has squared norm

$$
 P^{(1)}=\frac{\tau^2}{4N^2}
 \left[N+2\operatorname{Re}\sum_{k=1}^{N-1}(N-k)e^{ik\Delta}
 \exp\left(\sum_j\mu_j(e^{ik\theta_j}-1)\right)\right].
$$

The Poisson characteristic function sums all occupations. Both material endpoint diagonals are equal. In the interaction picture of the diagonal evolution the remaining hopping norm is at most $3/2$. No two-hop path ends at 10 as the owners have no common neighbour. The remaining amplitude error is at most $\varepsilon=e^{3\tau/2}(3\tau/2)^3/6$. Square $\max(0,\sqrt{P^{(1)}}-\varepsilon)$ and $\sqrt{P^{(1)}}+\varepsilon$ for the reported probability bounds, subject to rounding.

## Common waits

Take $m$ free field steps between exchanges along a sequence where all static phases approach one and the radiative phases approach their one-step rotations. This uses a single wait for both charges and every address. Indeed every integer relation $a\cdot v+b\cdot\theta\in2\pi\mathbb Z$ has $a\cdot v=0$ by the algebraic argument above. Thus $(0,\theta)$ satisfies every character relation of $(v,\theta)$ and belongs to the closed subgroup it generates on the finite torus. This is the torus form of Kronecker's approximation theorem. Equivalently average a continuous function over the first $m$ powers, check convergence to Haar measure on that subgroup for each character by geometric summation and extend by trigonometric approximation.

For fixed $N$ this gives strong convergence on finite photon sums and then on all vectors by unitarity. Take this limit before $N\to\infty$. It proves approximability by uniform waits to any fixed error. It gives no practical record budget. The waiting cost is of order $mN$ records. Using $\tau$ in their place as physical time would change the question.

### Vacuum projection error

The averaged generator now preserves radiative phase. Its vacuum block on the regular patch is $D_0 I+H_{\rm hop}$ with $(H_{\rm hop})_{ij}=-F_{ij}/2$ for neighbours. By the [area identity](../../../../SPEC.md#electric-seams) $18A-2C^\top C=T^\top T$, a mode at $\lambda=9$ would assign every owner a zero sum of its three surrounding face values. Subtracting across one owner edge makes the two opposite faces agree. The replay verifies that the opposite-face graph connects all 2,562 faces. The common value must vanish. Thus all radiative angles lie strictly between zero and $\pi/3$. No one- through six-photon configuration has the vacuum phase.

One hop has Poisson mean $\mu=q^2K_e/(2\kappa)$. The numerical all-edge maximum is 0.179865 for $K_e$. With $K_e\le0.18$ one has $\mu\le0.045$. The probability of at least seven occupations is bounded by $\mu^7/7!$ by the factorial moment. Write $P$ for vacuum in every tag sector. The degree bound gives

$$
 \|(1-P)\bar H P\|^2\le\delta^2=(3/2)^2\,0.045^7/7!
 <1.67\times10^{-13}.
$$

Starting in $P$, integrate the off-block coupling once for a norm bound $\tau\delta$ on the radiative component and again for $\tau^2\delta^2/2$ on the difference of vacuum components. A tag pointer of norm $M$ is diagonal between the blocks. Its mean error is at most $2M\tau^2\delta^2$. This bound concerns the finite chart only.

Parked stations change the material degree at their neighbours. All packet copies are at least 68 hops from those stations. Through exposure two, changing the diagonal there changes the output vector by at most $2e^3 3^{60}/60!$ since the first 60 hops agree in the interaction picture of the diagonal. This justifies removing the common diagonal.

For $C(t)=\langle\psi|e^{-itH_{\rm hop}}|\psi\rangle$ compare the signed Ramsey quadrature $Q(t)=\operatorname{Im} C(t)/t$. Use $[4Q(t/2)-Q(t)]/3$ at $t=1/256$. The hopping norm bounds its error on $s=-\langle H_{\rm hop}\rangle$ by $(5/12)(3/2)^5 t^4/120<6.2\times10^{-12}$ after the cubic sine term cancels. Alternating the sublattice signs reverses every contributing term, giving a phase-rate separation $2s$. For a finite packet these rates can have spectral spread.

## Fixed exposure on the mesh

Use the all-enrolled triangular subdivisions of the icosahedron with $K=2^\ell$ pitches per coarse edge. Take regular hexagon centres $x_0=Rn$ on the sector bisector with $R\to\infty$ and $R/K\to0$. Keep parked charges outside a ball of radius $cR$ around the launch for a fixed small $c>0$. The ruler and time are face pitch and exchange exposure. The following spatial result applies to the vacuum matrix with both material bands. We use the estimates in [sections 1–4 of the mesh proof](../mesh_limit/LIMIT.md), which control general mixed differences before contraction against the six-owner stencil. The final six-owner acceleration on its own would not determine a gradient for this experiment.

### From heat bounds to individual bond slopes

Let $d_a$ be one of the three outgoing owner hops of length $1/\sqrt3$ from the first sublattice. The corresponding dual face bond has unit direction $b_a$ perpendicular to $d_a$. A parallel seam at midpoint $z$ has cost $K_a(z)$ from the signed difference of its two incident faces, and amplitude $F_a(z)=\exp[-\alpha K_a(z)]$. Midpoints of each orientation form a translated triangular lattice. Write $K_1$ for the flat cost. A shift $\Delta_u$ through a lattice vector $u$ translates **both** endpoints of the covariance. Let $H$ be the integrated, spatially constant part removed, cone-minus-plane kernel of the mesh proof. Define

$$
 \mathcal K_a(x)=
 \left.(b_a\cdot\nabla_x)(b_a\cdot\nabla_y)H(x,y)\right|_{y=x}.
$$

At $z=x_0+O(1)$, for fixed unit lattice steps $u,v$,

$$
 R(K_a(z)-K_1)\longrightarrow\mathcal K_a(n),\qquad
 R^2\Delta_u K_a(z)\longrightarrow u\cdot\nabla\mathcal K_a(n),
 \qquad |\Delta_v\Delta_u K_a|\le C/R^3 .
$$

The last bound holds throughout a smaller ball of radius $c'R$. To verify these facts, first take the leading $\lambda^{-3/2}$ term. The one-hop cost uses one difference on each argument of the heat kernel. A simultaneous translation adds one difference by $T_u^x T_u^y-I=(T_u^x-I)T_u^y+(T_u^y-I)$, where $T$ denotes a shift. Repeat for the second translation. Thus each term has order $j=2,3,4$ respectively and at least one difference on each argument.

For heat age $s\le R^2$ the mesh estimates bound each differentiated kernel difference by
$$
 C_m(1+s)^{-1-j/2}(\sqrt{1+s}/R)^m .
$$
For $s\ge R^2$ use the two-endpoint estimate and $j-2$ further interior differences on nested cylinders of radius comparable to $R$. The bound is $C R^{2-j}s^{-2}$. After integration with $s^{1/2}ds$ and multiplication by $R^{j-1}$ the tails below $\epsilon R^2$ and above $TR^2$ are bounded by $C_m\epsilon^{(m+1-j)/2}+o(1)$ and $C/\sqrt T$ for $m>j-1$. On a compact interval of positive rescaled ages, section 3 of the mesh proof identifies the limits of the scaled spatial differences. In particular the third difference differentiates the diagonal in both arguments. The remaining analytic part of the c5 filter changes the cost by $O(R^{-3})$ uniformly on this patch by section 4. The same crude order on its translated differences suffices for all three assertions. This argument supplies no rate for either displayed convergence.

### An affine approximation with measured slopes

Put $t=\exp(-\alpha K_1)$, $\alpha=q^2/(4\kappa)$, $h=\alpha g/4$ and $g=(\sqrt3/2)/[2\pi(3/2)^{3/2}]$. The [angular moments](../clock_gradient/README.md#conditional-smooth-limit-with-all-scales-fixed) are $A\simeq0.1670895851$, $D\simeq0.3688087998$ and the [flat cost](../boundary.py) is $K_1\simeq0.1812894131$. Here $h$ denotes the angular scale and $D$ the angular moment. Contracting $-g\,\operatorname{diag}(D-A,D+A)/(4|x|)$ in radial and transverse order with the dual unit vector gives

$$
 L_a(x)=-\alpha t\mathcal K_a(x)
 =\frac{th}{|x|}\left[D-A+2A(\widehat d_a\cdot\widehat x)^2\right].
$$

For each direction choose one midpoint $z_a=x_0+O(1)$. Define $\rho_a$ by its scalar products with two primitive unit lattice directions $u$, setting $\rho_a\cdot u=\Delta_u F_a(z_a)$. Set $f_a=F_a(z_a)-\rho_a\cdot(z_a-x_0)$. The cost limits and the mean-value theorem give
$$
 f_a=t+L_a(n)/R+o(R^{-1}),\qquad
 R^2\rho_a\longrightarrow\nabla L_a(n).
$$
First differences of $F_a$ are uniformly $O(R^{-2})$ on the patch. The second differences are $O(R^{-3})$ by the cost bound and the quadratic product of the first differences. Hence for $1\ll w\ll R$,
$$
 F_a(z)=f_a+\rho_a\cdot(z-x_0)+O(w^2/R^3)
 \qquad (|z-x_0|\le 2w).
$$
Indeed connect $z_a$ to $z$ by $O(w)$ primitive steps. A negative step at the reference differs from the negative forward slope by at most one second difference. Each previous step changes a slope by at most one more such bound. Summing gives the stated error by [the finite path inequality](Band.lean). It is essential here to retain the **actual lattice slopes**. Replacing them by their limit before bounding the evolving packet could amplify an uncontrolled little-o error.

### Phase and recoil on translated copies

Freeze the coefficients at $f_a$. The two Bloch branches are

$$
 E_\pm(k)=D_0\pm\tfrac12\left|\sum_a f_a e^{ik\cdot d_a}\right| .
$$

At zero momentum the lower spinor is symmetric between sublattices. Set $S=\sum f_a$ and $b=\sum f_a d_a$. The Hessian is $B=\tfrac12(\sum f_a d_a d_a^\top-bb^\top/S)$. The last term permits the relative sublattice phase to relax. It is $O(R^{-2})$ because $\sum d_a=0$. The three directions give

$$
 E_-(0)=D_0-\tfrac32 t(1+hD/R)+o(R^{-1}),\qquad
 B_{r,\perp}=\tfrac14 t[1+h(D\pm A/2)/R]+o(R^{-1}).
$$

Take $w=R^{1/4}$ and a real, compact, radial $C^2$ envelope $\psi(x)\propto \phi((x-x_0)/w)$ sampled equally on the two sublattices, with $\phi$ supported in the unit disc. Keep **the same width** on the four translated copies. For each orientation the sum of $\psi_i\psi_j$ over its bonds tends to $1/2$ by a Riemann sum. Translating the packet by a triangular step $u$ shifts each gain term by $(\rho_a\cdot u+O(w/R^3))\psi_i\psi_j$. Thus the near-minus-far gain difference divided by $2d$, $d=\sqrt3/2$, is
$$
 E'_R=-\tfrac12\sum_a\rho_a\cdot n+o(R^{-2})
      =\frac{3thD}{2R^2}+o(R^{-2}).
$$
The same argument with each term weighted by $(n\cdot d_a)^2$ gives the recoil slope $-th(D+A/2)/(4R^2)+o(R^{-2})$, and the opposite sign of the $A$ term for a transverse impulse. Width-dependent offsets in the packet mean phase can exceed the geometric shift itself. They cancel in these translated differences. For log slopes the phase and mobility tend to $D_0-3t/2$ and $t/4$, respectively. No derivative of a little-o term was taken. In a sequence of quadrature simulations one may shrink the extrapolation times to $1/R$ and $1/(2R)$ and take mean errors $o(R^{-3})$ for a slope error $o(R^{-2})$. The fixed Level 4 settings give no such all-scale resolution.

### Why the centroid follows that gradient

Keep $\tau$ fixed. The packet concentrates at $k=0$ in the lower spinor. The calculation below retains both bands.

1. Centre $X$ at the launch hexagon. The unit-disc support condition gives initial radius at most $w$. Leaving radius $2w$ requires at least order $w$ hops. All parked compensators and their missing material contacts are outside this enlarged disc. Assume the reported position grows at most polynomially in $R+m$ after $m$ hops, uniformly in $K$. The developed pointer has this property. Each contributing face coordinate is bounded by its face distance to the pole, and adjacent owners share two incident faces. The maximum incident distance rises by at most one per hop. Outside the three developed sectors the omitted heights count as zero. Thus even the centred reading is bounded by $C(R+m+1)$. At fixed $\tau$, multiplying the factorial tail by this bound still gives decay faster than any power of $R$, independently of $K$. We may compute on the inversion-symmetric disc of radius $2w$ with the local diagonal held constant.
2. Freeze the coefficients at $f_a$ and retain the mesh-linear term at each bond midpoint. The frozen packet has zero centroid displacement by inversion symmetry. The linear perturbation is $V=\tfrac12\sum_j\{X_j,W_j\}$, where $W_j$ is the constant hopping operator with coefficients $(\rho_a)_j$ and the same factor $-1/2$. The spatial remainder has norm $O(w^2/R^3)$ on this ball and $V$ has norm $O(w/R^2)$. Duhamel expansion bounds their errors on the centroid by $O(w^3/R^3+w^3/R^4)=o(R^{-2})$ at fixed $\tau$. Replacing the frozen evolution inside the linear response by the flat operator $H_0$ at $t$ adds $O(w^2/R^3)$. Evaluate that first-order term on the uncut lattice using the same factorial estimate.
3. Put $U_s=e^{-isH_0}$ and $X_j(s)=X_j+A_j(s)$, with $A_j(s)=iU_s^\dagger\partial_j U_s$ in physical site Fourier coordinates. Also set $W_j(s)=U_s^\dagger W_j U_s$. The response of $X_i$ is the integral from zero to $\tau$ of $i\langle[V(s),X_i(\tau)]\rangle$.
4. For a smooth translation-invariant matrix $C(k)$ the packet expectation tends to the symmetric-spinor average of $C(0)$. Also $\langle\{X_j,C\}\rangle=o(1)$. To see both rules in real space fix a translation in its kernel. The overlap Riemann sum tends to the product of the constant spinor components. Its centred first moment vanishes in the integral by reflection about the midpoint of the two envelope factors. On mesh $1/w$ the compact $C^2$ product has second-order quadrature error. Multiplication by $w$ for the first moment still gives $O(1/w)$. The kernels here have absolutely summable coefficients with every required moment by their exponential series. These rules apply uniformly to $R^2 W_j(s)$ and its needed derivatives for bounded $s$.
5. At $k=0$, $\partial_i H_0=0$, $A_i(s)=0$ and $\partial_j A_i(s)=s\,\partial_{ij}H_0$. At that momentum $W_j$ and $\partial_{ij}H_0$ are multiples of the sublattice exchange matrix and commute with $H_0$. Expand the commutator in step 3. Anticommutators with a bare $X_j$ have vanishing scaled expectation by step 4. Terms with an undifferentiated $A$ vanish at zero momentum. The surviving terms are

$$
 \tfrac12\sum_j
 \{\partial_i A_j(s)-\partial_j A_i(\tau),W_j(s)\}.
$$

On the symmetric spinor these give $(s-\tau)(t/4)(-\tfrac12\sum_a(\rho_a)_i)$ up to $o(R^{-2})$. The sum here is a spatial slope, while derivatives of the Fourier operators are momentum derivatives. Integration gives the inward centroid shift

$$
 -n\cdot\Delta X(\tau)=
 \frac{\tau^2}{2}\frac{3t^2hD}{8R^2}+o(R^{-2}).
$$

Thus for each fixed positive exposure the [four translated phase readings](README.md#predict-the-motion-before-recording-arrival) times recoil predict the projected drift through order $R^{-2}$. The same argument at the second derivative uses the terms through degree two of the finite-hop expansion. Equivalently all the fixed-time estimates above hold on a fixed bounded complex time disc with the adjoint evolution continued as $e^{isH_0}$, since the generators are bounded and the factorial tails are uniform there. Cauchy's derivative formula then gives the same acceleration coefficient at zero.

[Lean](Band.lean) checks the finite path bound, scalar recoil minimization, two-harmonic inversion, directional contractions, force normalization, time polynomial and unequal-load test. The operator limits are mathematical arguments in prose. A [separate honeycomb propagation](test_band.py) supplies the smooth directional correction and flat cost, evolves through exposure one and compares the actual mean to this coefficient. At widths 3, 6, 12 and 24 with $R=2w^2$ it returns fractions 0.90181, 0.97497, 0.99371 and 0.99843. This second numerical scaling differs from the proved choice $w=R^{1/4}$. It checks the coefficient and gives no bound on the finite mesh error. The spatial limit covers the projected vacuum matrix. Extending it to a common-wait protocol with unrestricted photon exits would need an $o(R^{-2})$ estimate on their effect or a separate cancellation proof. Nothing here converts the exposure to proper time.
