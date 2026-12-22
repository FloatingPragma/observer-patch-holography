# Chime · What the corner reports predict

## 2a · Observer measurements and effective quantum fields

Two homes at a seam share one noisy comparison, with opposite signs in their local orientations. Each corner also reports its rate. An observer such as home 0 who receives the complete preparation transcript can predict the mean of a later reading. Subtract that prediction. Across repeated preparations the residuals have a common law, even when the preparation transcripts differ.

**Claim.** On the fully enrolled refinements in [the sphere construction](SPHERE.md), the centred, nonconstant part of the ideal monitored memories converges in smeared two-point functions to the free massless scalar field on the icosahedral surface. On flat patches the ordered limits below give the relativistic field in two space dimensions and one time dimension. The error estimate holds for every preparation transcript. The theorem assumes the canonical meters, gates, recording precision and schedule specified below. It establishes neither a finite oscillator cutoff nor a physical calibration of elapsed time.

### What is supplied and what is measured

Use [the comparison circuit](memory.py) with action unit one. Write $A$ for the diagonal matrix with the number of triangles incident on each corner divided by six. Each row of $C$ takes the lower numbered corner minus the higher numbered corner along one edge. Put $B=CA^{-1/2}$ and $K=B^\top B$. Each corner has an oscillator with $[x_i,p_j]=i\delta_{ij}$. The inputs are independent centred pure Gaussians with variances $1/2$ in both quadratures. Each home adds a third of its signed gain over its last three load comparisons to the momentum at each of its corners. This declared coupling changes the predicted means. The covariance result holds even at zero gain.

At level $L$ choose

$$
h=1/3,\qquad s=h\,2^{-L},\qquad m=(4+L)4^L .
$$

One preparation round compares all components of $Bx$, then all of $p$, then all of $Bx$, with respective fractions $f=1/2,1,1/2$. The operators within each group commute. For the linear observable $F$ the instrument with real outcome $y$ is

$$
M_y=(fs/\pi)^{1/4}
  \exp[-fs(F-y)^2/2]\exp[-ifhF^2/2].
$$

Integrating $M_y^\dagger M_y$ gives the identity. Every outcome is kept. In the $F$ representation, the product of the two real Gaussian factors at arguments $u\pm d/2$ is proportional to
$\exp[-fs(u-y)^2]\exp[-fs\,d^2/4]$.
Fourier transformation in $d$ gives independent readout noise of variance $1/(2fs)$ and conjugate recoil of variance $fs/2$. The quadratic phase supplies a shear. Thus the positive Gaussian phase-space sampler in [monitor](memory.py) draws the joint law of the reports, including the disturbance of later measurements. Its private integration variables are unnecessary for the inference.

The two copies of a seam report count once. For example, the gate comparison uses the final edge report multiplied by $\sqrt{s}$ and the local sign. The inference below requires all edge and rate reports, with their round and position in the round. Access to that transcript is a condition. A home with only its three last gate readings lacks it.

### Conditioning on the transcript

Let $V$ have orthonormal columns diagonalizing $K$ on its positive subspace, with eigenvalues $k$. The omitted direction is proportional to $A^{1/2}\mathbf 1$. Seam differences annihilate it. Orthogonal transformation separates the product input, including its deterministic shifts, into independent modes. The columns of $BV\,\mathrm{diag}(k^{-1/2})$ are orthonormal. Transform the edge reports onto these columns and the rates onto $V$. The unused edge directions carry pure meter noise. The unused rate direction belongs to the decoupled centre mode. This restricts the observables without assuming that the original total flux vanishes.

For one mode write $R=(x,p)^\top$, mean $\mu$, symmetrized covariance $G$, and $F=l^\top R$, with $l=(\sqrt{k},0)^\top$ or $(0,1)^\top$. Let $J$ have upper right entry 1, lower left entry $-1$, and zero diagonal. Conditional on the preceding reports,

$$
S=l^\top G l+1/(2fs),\quad e=y-l^\top\mu,\quad H_f=I+fhJll^\top .
$$

Ordinary Gaussian conditioning followed by independent recoil and the shear gives

$$
\mu'=H_f(\mu+Gl\,e/S),\qquad
G'=H_f\big[G-Gll^\top G/S+(fs/2)Jll^\top J^\top\big]H_f^\top .
$$

These are the updates in [condition](conditioning.py). The innovation $e/\sqrt S$ is a standard normal conditional on the past, hence independent of it. This supplies a check on the recorded sequence. No choice of favourable reports enters the covariance update. The reader can subtract the propagated conditional mean from a later readout. This subtraction has the same centred linear statistics as cancelling the displacement once at release. The sampler leaves the displacement in place.

### Why the fluctuations approach the quiet ones

Write the centred mode wave function as proportional to $\exp(-X x^2/2)$ with $\operatorname{Re}X>0$. Initially $X=1$. Its position variance is $1/(2\operatorname{Re} X)$ and its symmetrized mixed covariance is $-\operatorname{Im}X/(2\operatorname{Re}X)$. A reported value changes the linear term. The edge half step adds $zk/2$ to $X$, where $z=s+ih$. In momentum space the width is $1/X$, so the middle step adds $z$ to this reciprocal. Hence the round acts by

$$
X'=\frac{X+zk/2}{1+z(X+zk/2)}+zk/2
   =\frac{dX+zW^2}{zX+d},\quad
d=1+z^2k/2,\quad W=\sqrt{k(1+z^2k/4)} .
$$

Use the principal square root. The fixed points are $\pm W$. Taking the ratio of the differences from them gives exactly

$$
r_m=\frac{X_m-W}{X_m+W}
=\frac{1-W}{1+W}\exp[-4m\,\operatorname{asinh}(z\sqrt{k}/2)] .
$$

Indeed $d\pm zW=\exp[\pm2\operatorname{asinh}(z\sqrt k/2)]$. The initial ratio has modulus below one. Since $\operatorname{Re}\sinh(a+ib)=\sinh(a)\cos b$, the principal inverse at positive real part obeys $\operatorname{Re}\operatorname{asinh}(u+iv)\ge\operatorname{asinh}u$ for $u>0$. For the smallest positive eigenvalue $k_1$,

$$
|r_m|\le\rho_L=\exp[-4m\,\operatorname{asinh}(s\sqrt{k_1}/2)] .
$$

The field step and refinement theorems in [Screen Microphysics](../../../paper/screen_microphysics_and_observer_synchronization.tex) give $k\le9$ and $k_1=(3/2)\Delta_L^2\mu_{1,L}$, where $\Delta_L=2^{-L}\Delta_0$ and $\mu_{1,L}\to\mu_1>0$. Thus $ms\sqrt{k_1}$ grows proportionally to $4+L$. The extra factor in the preparation length matters for a uniform bound on the lowest modes.

Set $\omega=\sqrt{k(1-h^2 k/4)}$. Since $\operatorname{Re}W\ge\omega$, factoring $W^2-\omega^2$ gives

$$
|W/\omega-1|\le\frac{k s\sqrt{s^2+4h^2}}{8(1-h^2k/4)}
\le d_L=\sqrt5\,s/2 .
$$

Consequently $|X_m/\omega-1|\le d_L+2(1+d_L)\rho_L/(1-\rho_L)$ uniformly, which tends to zero. For an exact finite bound put

$$
\epsilon_L=\max_{k>0}\left|\frac{X_m-\omega}{X_m+\omega}\right|,
\qquad \eta_L=\frac{2\epsilon_L}{1-\epsilon_L}.
$$

In variables $(\sqrt\omega x,p/\sqrt\omega)$ the target covariance is $I/2$. Twice the actual covariance has determinant one and trace $(|X_m|^2+\omega^2)/(\omega\operatorname{Re}X_m)$. Its eigenvalues are $(1+\epsilon)/(1-\epsilon)$ and its reciprocal with the individual mode ratio $\epsilon$. Thus the relative covariance error in operator norm is at most $\eta_L\to0$. [check_width](conditioning.py) compares this width calculation with the independent covariance recursion.

### Release, clocks and the two limits

At release the meters are removed. One round retains both half kicks and the drift, in that order. For each positive mode this gives

$$
x'=\cos\theta\,x+h p,\quad p'=-h\omega^2 x+\cos\theta\,p,\qquad
\theta=2\arcsin(h\sqrt k/2),\quad \sin\theta=h\omega .
$$

It rotates the normalized variables above. To compare at the same stage of a round as the screen paper use $E=Bx$ and $b=A^{-1/2}(p+hKx/2)$. Substitution gives $b'=b-hA^{-1}C^\top E$ and $E'=E+hCb'$, with $[E_s,(Ab)_f]=iC_{sf}$. The projected centre mode drops out of this commutator. The conserved quadratic form becomes $\sum_k(p_k^2+\omega_k^2 x_k^2)$, so the target width is exactly the one used in the paper.

For any two real linear combinations $U,V$ of free readings, even at different counts, pull them back to release by these rotations. Their commutator is independent of the preparation. By the covariance bound,

$$
|\langle UV\rangle_m-\langle UV\rangle_{\rm quiet}|
\le\eta_L\sqrt{\langle U^2\rangle_{\rm quiet}\langle V^2\rangle_{\rm quiet}} .
$$

Here every reading is centred. The same estimate holds for sums over many counts since each sum pulls back to one linear form. This is an absolute error estimate even for a vanishing cross correlation.

* **Fixed surface.** Use the mean-zero Lipschitz averages of the ground-state corollary of [Screen Microphysics](../../../paper/screen_microphysics_and_observer_synchronization.tex), with the staggered $b$ above. Give a release round coordinate interval $h\sqrt{3/2}\,\Delta_L$ in units with long-wave speed one. The corollary gives bounded quiet variances and convergence at bounded rescaled times. The inequality transfers that conclusion to the conditioned reports.
* **Flat patch.** First take fixed finite seam weights and counts on patches receding in lattice hops from the twelve exceptional corners. Their quiet variances are bounded since $k/(2\omega)$ is bounded. The inequality gives the same limiting kernels as the quiet ones. Apply the patch-field theorem in [Recovering Observer Spacetime](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) to the resulting infinite lattice. With lattice spacing $a$, count $r$, coordinate time $T=h\sqrt{3/2}\,a r$ and field $(\sqrt{3/2}/((\sqrt3/2)a))^{1/2}A^{-1/2}x$, the smooth spatial differences smeared in space and time converge as $a\to0$ to the field with ordered two-point kernel

$$
D(T,X)=\int \frac{d^2p}{(2\pi)^2\,2|p|}\,
        e^{ip\cdot X-i|p|T}.
$$

The theorem extends the comparison to other smooth rapidly decreasing weights by subtracting a spatial average whose radius then tends to infinity. The order of limits matters. The finite experiment counts local rounds between identified probes. Its step convention gives no conversion to a physical clock.

### Reading both parts of the ordered product

The early pointer in [monitor](memory.py) reads every $x_i$ with independent noise of variance $1/2$ and disturbs each momentum by independent noise of variance $1/2$. The independently chosen signs $j_i$ kick the momenta. The late pointer reads position after $r=2^L$ free rounds. Subtract the two conditional means predicted from preparation alone, leaving the random kick in the late reading. Write $Y_i,Z_l$ for these residuals, projected onto the positive modes, and project the signs by the same orthogonal change of basis. For $U=x_i(0)$ and $V=x_l(r)$ in this basis,

$$
\mathbb E[Y_iZ_l]=\tfrac12\langle UV+VU\rangle,\qquad
\mathbb E[j_iZ_l]=-i\langle[U,V]\rangle,\qquad
\langle VU\rangle=\mathbb E[Y_iZ_l]-\tfrac i2\mathbb E[j_iZ_l].
$$

Indeed the early imprecision is independent of the recoil. Only the free propagation of the initial quadratures contributes to the first cross moment. In the second, the projected signs have identity covariance, so they select the coefficient of $p_i(0)$ in $V$. The canonical commutator identifies that coefficient. The early variance includes the known pointer noise. The late variance includes both recoil and the imposed kicks. Treating those variances as undisturbed would bias a test.

These identities predict ensemble averages. A single transcript fixes its conditional means and supplies samples. Testing another lag or a different intervening measurement requires the corresponding preparation and detector protocol. Gaussian pairing extends convergence to fixed products of smeared linear readings. Coincident powers, a finite memory bound and a reconstruction of an interacting field require further arguments. A classical linear process with the same Gaussian noise and recoil reproduces these pointer statistics. The canonical algebra is an input to the quantum interpretation, and the reports alone leave that alternative viable.
