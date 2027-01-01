# How quickly can a physical pointer approach the two-date limit?

**[PC-002182](https://openrsi.foundation/openrsi-physics/commons/p/PC-002182/) · Two equally probable delays, separated by $2a>0$.** This result concerns the particular [nonnegative-recoil apparatus](POINTER.md) with an unmarked time target. The clock and the pointers are supplied. Nothing here prices a unit of microscopic repair.

Let $c(R)$ be the infimum of $e\tau/\hbar$ over that apparatus, including arbitrary classical processing, with mean recoil energy at most $R\hbar/a$. Write $g_\xi$ for the positive, **full-line normalized** ground state of $H_\xi=-\partial_x^2+(|x|-\xi)^2$, with energy $\mu(\xi)$. Use the [optimum](REGION.md) $\xi_*$, $\Theta_0=\mu(\xi_*)$. Then

$$
 \lim_{R\to\infty}R^5\left(c(R)-\frac{\Theta_0}{2}\right)
 =\frac{16\xi_*^7 g_{\xi_*}(0)^2}{20\pi}.
$$

Only one Fourier tail is lost. Cutting off both tails at the same distance would pay twice the leading cost. [Chen's stationary-noise result, §6.4](https://github.com/bochencs/pc2182-energy-event-time-joint-measurement-uncertainty/blob/e881c7c5aea6ee23182d0b0252ad2a5189ff5ba3/paper/stationary.tex) gives the general obstruction to exact attainment with bounded noise. The question here is the sharp cost of approaching the boundary at this two-point target.

## The tail and the cost of removing it

Use unitary Fourier transform with kernel $e^{-ikx}/\sqrt{2\pi}$. The equation for $g=g_\xi$ gives a jump $J_\xi=-4\xi g(0)$ in $g'''$ at zero. Derivatives through order two agree. Integration by parts on each side gives

$$
 \widehat g(k)=\frac{J_\xi}{\sqrt{2\pi}\,k^4}+O(|k|^{-5}),\qquad
 \partial_k\widehat g(k)=O(|k|^{-5}).
$$

Indeed the fourth distributional derivative is $J_\xi\delta_0$ plus a piecewise smooth function with integrable derivative on each side. For the second estimate apply the same calculation to $xg$, where the jump vanishes. The bounds are uniform for $\xi$ near $\xi_*$. On a compact parameter interval the energies are bounded, local solution bounds follow from normalization and the equation, and outside a fixed interval a Gaussian with exponent $-x^2/4$ is a positive supersolution. Comparison bounds the tails uniformly. Integrating the equation from infinity bounds $g'$ there and differentiation gives the higher one-sided estimates.

Thus the lost kinetic energy below $-T$ is

$$
 \int_{k<-T} k^2|\widehat g(k)|^2\,dk
 = A_\xi T^{-5}+O(T^{-6}),\qquad A_\xi=J_\xi^2/(10\pi).
$$

**A uniform estimate with the leading coefficient.** For $v\perp g_\xi$ in the quadratic form domain write $D_\xi(v)=\langle v,(H_\xi-\mu(\xi))v\rangle$ in form sense. For $\xi$ near $\xi_*$,

$$
 \int_{k<-K} k^2|\widehat v|^2\,dk\ \le\ (1+o(1))D_\xi(v)
 \quad(K\to\infty)
$$

uniformly in $v$. To prove it normalize $D_\xi(v)=1$. The oscillator gap has a positive lower bound on a compact neighbourhood by continuity and simplicity. Hence the norms of $v,v',xv$ are bounded. On any putative violating sequence take a subsequence with parameter converging, $v$ converging strongly in $L^2$ by local compactness and the tail bound, and the two other terms converging weakly. Write $v_\infty$ for the limit. On every fixed frequency interval the kinetic energy converges. The potential term is lower semicontinuous and the subtracted mass term converges. Thus the limsup of the escaping kinetic energy is at most $1-D_{\xi_\infty}(v_\infty)\le1$, on letting the fixed interval grow. This proves the estimate. It also applies component by component with the same constant.

## Upper bound by a one-sided pointer

Set $\ell=a/\xi_*$. The scaled time variable is $x=t/\ell$ and the energy coordinate of the noise is $k=\ell u/\hbar$ in the Fourier convention of [the pointer calculation](POINTER.md). Multiply $\widehat g_{\xi_*}$ by a smooth cutoff zero below $-T$, one above $-T+1$, with bounded slope independent of $T$. Call the inverse transform before normalization $h$. Then

$$
 D_{\xi_*}(h)=D_{\xi_*}(h-g_{\xi_*})\le A_{\xi_*}T^{-5}+O(T^{-6}).
$$

Here $D$ denotes the same form on all vectors. The kinetic part of the difference has this bound by the tail formula. For $w=h-g$ the remaining shifted potential term is bounded above by $\int (x^2-2\xi_*|x|)|w|^2 dx\le\|xw\|^2$ because $\mu(\xi_*)=\xi_*^2$. This suffices since $\|x(h-g)\|^2$ is the squared norm of the Fourier derivative of the removed part. Normalization changes the squared norm by $O(T^{-7})$. The cutoff is real, so the resulting time density is even. Assignment to the nearer delay is exact for equal weights.

Take the independent second energy coordinate $\ell b/\hbar$ supported between $-T-1$ and $-T$. The wedge $u\ge b$ holds. The scaled mean of $u$ is $O(T^{-6})$ by evenness before cutoff and the first moment lost in the tail. With $T=R/\xi_*-2$ the mean recoil budget holds for all sufficiently large $R$. The product is at most half the weighted sum at this scale, giving the claimed upper coefficient.

## Lower bound allowing arbitrary processing

By the upper bound we need only examine sequences with $2e\tau/\hbar-\Theta_0=O(R^{-5})$. Balance the two terms for the reported budgets by setting $\ell=\sqrt{\hbar\tau/e}$, $\xi=a/\ell$. Use the independent displacement from [the averaging argument](POINTER.md). In the resulting scaled time wavefunction $U$, a component $U_c$ includes the second energy coordinate $b$, any spectator coordinate and the two displacements. Write $\Delta_E$ for the energy displacement. The shifted transform is supported at

$$
 k\ge B_c=\ell(b+\Delta_E)/\hbar,\qquad
 \int\!dc\int (k-B_c)|\widehat U_c(k)|^2\,dk \le R/\xi.
$$

The integral is the scaled mean of the original recoil. Translating the reading changes the edge and the frequency together. The averaged displacement is independent of the raw pair. Its time translation changes no energy modulus. These statements also apply to a mixed pointer by purification.

The total norm is one. The measured energy budget bounds $\int\|U'_c\|^2dc$ by $\ell^2e^2/\hbar^2$. The distance to the two-atom target bounds the mean squared distance to the nearer atom from above. Consequently

$$
 2e\tau/\hbar\ \ge\ \mu(\xi)+\int D_\xi(v_c)\,dc,\quad
 U_c=s_c g_\xi+v_c,\quad v_c\perp g_\xi .
$$

In particular $\xi\to\xi_*$ by strict monotonicity on either side of the unique minimum. The uniform gap implies $m=\int|s_c|^2 dc=1-O(R^{-5})$. Put $L_c=\max(0,-B_c)$. Since $k\ge B_c$, one has $L_c\le k-B_c+|k|$. Thus
$\int L_c |s_c|^2dc\le R/\xi+O(1)$ by the bounded second moment in $k$ and $|s_c|^2\le\|U_c\|^2$.

Set $K=\sqrt R$. Below $-(L_c+K)$ the Fourier transform of $v_c$ is exactly $-s_c\widehat g_\xi$. The uniform estimate and the tail formula give

$$
 \int D_\xi(v_c)\,dc
 \ge (A_{\xi_*}-o(1))\int \frac{|s_c|^2}{(L_c+K)^5}\,dc
 \ge (A_{\xi_*}-o(1))\frac{m^6}{(R/\xi+O(1)+Km)^5}.
$$

The last inequality is Jensen's inequality under the normalized weights $|s_c|^2/m$. Taking the lower limit gives the matching product coefficient $A_{\xi_*}\xi_*^5/2$. There is no assumption of a sharp cutoff shared by all components or a bound on the largest individual recoil.
