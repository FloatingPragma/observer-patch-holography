# 2a · The field read from thermal memories

Home 0 compares the early and late positions after accounting for the mean predicted from the monitored preparation. This reader uses all signed differences and momentum reports. It sets aside the initial occupation tickets. Measuring the occupation before the initial displacement and averaging over its answer preserves a thermal input because the density operator is diagonal in occupation. Conditioning on a particular number ticket would give a different problem.

**Result.** With mean occupation one, the centred nonconstant readings have the same ideal free scalar limit as in [Chime](../chime/FIELD.md). This includes unequal times. The [finite instruments](CUTOFF.md) recover the corresponding ordered characteristic functions for the smooth position comparisons specified below. The theorem uses the declared canonical meter, phase coupling and clock convention. The load history sets the displacement. It supplies no vacuum correlations.

## How the initial uncertainty is lost

Keep the area weights and complete enrollment of [the field proof](../chime/FIELD.md). Work on one positive eigenvalue $k$ of the weighted difference Gram matrix. The orthogonal change of basis preserves an input covariance $vI$, where $v=3/2$. The constant weighted mode is excluded from the readings. Conditioning on each pointer changes the mean by the measured innovation. In the covariance update of that proof start with $G_0=vI$. For a fixed schedule the covariance is independent of the reported values. All preparation answers contribute.

To see why this update converges, write the centred density kernel in position variables $u=(x,x')^\top$ as a constant times $\exp(-u^\top A u/2)$. The quadratic coefficient and initial value are

$$
A=\begin{pmatrix}a+ib&-Y\\-Y&a-ib\end{pmatrix},
\qquad
A_0=\begin{pmatrix}v+1/(4v)&1/(4v)-v\\1/(4v)-v&v+1/(4v)\end{pmatrix}.
$$

Indeed the initial kernel is proportional to $\exp[-(x+x')^2/(8v)-v(x-x')^2/2]$. At any round, evaluating on the diagonal and Fourier transforming the difference gives

$$
G_{xx}=\frac{1}{2(a-Y)},\qquad G_{xp}=-bG_{xx},\qquad
G_{pp}=\frac{a+Y}{2}+b^2G_{xx}.
$$

Here $G_{xp}$ is symmetrized. The determinant can exceed $1/4$.

Put $h=1/3$, $s=h2^{-L}$, $m=(4+L)4^L$ and $Z=\mathrm{diag}(s+ih,s-ih)$. The two signs are the two sides of the density kernel. Each difference half step adds $kZ/2$. For the momentum comparison the Fourier transform replaces $A$ by $J A^{-1}J$ with $J=\mathrm{diag}(1,-1)$. Add $Z$ and transform back. Since $JZJ=Z$, this operation sends its input $U$ to $(U^{-1}+Z)^{-1}$. The real parts remain positive definite under inversion and addition. The observed numbers enter only the linear and constant terms.

Define diagonal matrices $D=I+kZ^2/2$ and $W=\sqrt{k(I+kZ^2/4)}$ using principal roots. Combining the three operations gives

$$
A'=(DA+ZW^2)(ZA+D)^{-1}.
$$

The order of factors matters. Subtracting and adding $W$ on the left factors the two numerators as $(D\mp ZW)(A\mp W)$. Thus with $R=(A-W)(A+W)^{-1}$,

$$
R'=(D-ZW)R(D+ZW)^{-1},\qquad
R_m=P R_0 P,\quad P=\exp[-2m\,\operatorname{asinh}(Z\sqrt{k}/2)] .
$$

The initial norm is bounded independently of level. The smallest eigenvalue of $A_0$ is $1/3$, so $\|(A_0+W)^{-1}\|\le3$ by the real part bound, and $\|W\|$ is bounded since $k\le9$. For $k_1$ the first positive eigenvalue,

$$
\|R_m\|\le C\exp[-4m\,\operatorname{asinh}(s\sqrt{k_1}/2)] .
$$

This uses $\operatorname{Re}\operatorname{asinh}(u+iv)\ge\operatorname{asinh}u$ for $u>0$, by taking the real part of the hyperbolic sine. The refinement theorem of [Screen Microphysics](../../../paper/screen_microphysics_and_observer_synchronization.tex) gives $k_1$ proportional asymptotically to $4^{-L}$ with positive coefficient. Hence the bound vanishes.

For $\omega=\sqrt{k(1-h^2k/4)}$, factoring the difference of squares gives $\|W/\omega-I\|\le\sqrt5\,s/2$. Recover $A_m=(I-R_m)^{-1}(I+R_m)W$. Thus $A_m/\omega\to I$ uniformly on positive modes. The covariance formulas give

$$
\eta_L=\max_{k>0}\|2S G_m S^\top-I\|\to0,\qquad
S=\mathrm{diag}(\sqrt\omega,1/\sqrt\omega).
$$

Free rounds rotate these normalized variables. Pulling each linear reading back to release bounds its covariance error with any other by $\eta_L$ times the product of their quiet standard deviations. The commutator is unchanged. The staggered rate, the compact surface limit and the successive flat patch and continuum limits therefore apply as in [the release argument](../chime/FIELD.md). This uses the quiet-state limit of the screen paper and the patch-field theorem of [the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) on the same fully enrolled graphs.

## Numerical check

The following checks compare the matrix power with direct Gaussian covariance updates on every positive mode. They evaluate the law without sampling detector noise. The second column is the largest absolute difference of covariance entries in one double-precision calculation. The determinant column shows the largest excess above $1/4$.

| Level | Difference | Excess determinant | Relative covariance error |
| ---: | ---: | ---: | ---: |
| 0 | 4.5 × 10⁻¹⁶ | 0.003210 | 0.346051 |
| 1 | 8.9 × 10⁻¹⁶ | 0.000545 | 0.167089 |
| 2 | 1.7 × 10⁻¹⁵ | 0.000113 | 0.085204 |
| 3 | 3.4 × 10⁻¹⁵ | 0.0000214 | 0.042280 |

These checks use $G_0=1.5I$ and the two half difference updates around the full momentum update. The pure-input determinant check in the original Chime reader would reject these mixed covariances. The table concerns the ideal circuit. It gives no measurement error or finite truncation tolerance.

## What finite records recover

Let $H_r$ propagate a momentum impulse to position at release count $r$. For early and late position weights $t,u$, subtract the predicted means and the known late displacement from the recorded random kick. Independent early noise and momentum recoil give a multiplier
$\exp[-(\|t\|^2+\|H_r^\top u\|^2)/4]$
on the ideal centred Weyl characteristic function. Divide by that multiplier. To obtain the late exponential times the early exponential multiply also by $\exp(iu^\top H_r t/2)$, from $[x_i(0),x_j(r)]=i(H_r)_{ji}$. The same coefficient is the ideal signed response obtained by averaging the late report against the independent early kick. The ordering phase uses this canonical response. The finite matrices need no exact canonical commutation relation.

For a fixed smooth position average at spacing $\Delta_L=O(2^{-L})$, each coefficient is $O(\Delta_L^{3/2})$ on $O(\Delta_L^{-2})$ sites. Removing the weighted constant preserves these orders. Thus the combined one-norm is $O(2^{L/2})$, eventually below the gate budget $T^2$ in [the cutoff estimate](CUTOFF.md). The squared two-norm is $O(2^{-L})$. At fixed rescaled times $r=O(2^L)$, $\|H_r\|\le rh$ by the sine formula. The base-two logarithm of the inverse noise multiplier is therefore $O(2^L)$, eventually below $(4+L)2^L$. Fixed local differences at fixed counts also fit. The calibrated absolute error is at most $3\,2^{-L-8}$ for these bounded Fourier comparisons.

This transfers the ordered characteristic limit after averaging over the reports and flags. The limiting Gaussian characteristic function fixes the ordered kernel. Taking derivatives of the finite approximants would require additional moment bounds. The estimate gives no uniform error conditional on a rare transcript, no fixed memory size for every level and no practical sample bound for a large noise correction. [Repeated position probes](DISPERSION.md) have a separate disturbance budget.
