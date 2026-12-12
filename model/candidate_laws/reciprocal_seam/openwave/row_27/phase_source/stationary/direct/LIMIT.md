# A moving compact source and a directed pilot

This concerns the [passing-beam comparison](NOTE.md) on the regular plane in the vacancy-free single-stock sector with the registered free field step and dressed exchanges. Let $K$ be a fixed number of single stocks different from the upper background. Initially they are within a fixed number of pitches of $x=-R$. Their internal state, prior field correlations and opening phases can be arbitrary. They are the only mobile matter. There are no gates triggered by external knowledge of the pilot. The same contact program acts in the illuminated and unilluminated trials.

Allow $N\le C_0R$ free comparisons for fixed $C_0$ and a total absolute material exposure $L\le R/4$ through the last reading. One unit of exposure can apply the simultaneous sum of all odd exchange terms. This also permits any subset and bounded time-dependent coefficients of magnitude at most one. A prehistory can be included in $L$ from the stated compact support. The coefficient $1/4$ is a sufficient bound. The argument gives a larger interval, and a source held in a compact region needs no such speed bound.

**Result.** In the tagged magnetic means, the difference from free transmission on every face at every tested comparison is $O(e^{-aR})$ for some $a>0$, both for a bounded pilot amplitude and for its derivative at zero. Here the tagged reading subtracts the unilluminated record for the same source. The same bound holds after subtraction of two source preparations. With the long-wave family below the bound is $O(e^{-a\sqrt R})$. The constants can depend on the fixed program bounds. All estimates are for the plane, without winding paths.

## 1. Directional localization inside the dependency cone

Write $\sigma=\sqrt R$, $k_0=1.2$ and $k_*=(0,k_0)$. The initial electric loops in [the experiment](NOTE.md#what-the-observers-do) give integrated field $U_n=C f_n$ with $f_0=0$, $f_1=f$. For the three unoriented unit directions $b_i$ and dual wave vector $k$, the symbol is
$$
 \lambda=4\sum_i\sin^2(k\cdot b_i/2),\qquad
 \theta=2\arcsin(\sqrt\lambda/6),\qquad
 \widehat f_n=\widehat f\,\frac{\sin(n\theta)}{\sin\theta}.
$$
The bound on the last ratio is $n$, including its limiting value. The omitted Gaussian outside the launch hexagon has $\ell^1$ norm bounded by a polynomial times $e^{-c_1R^2/\sigma^2}$. It remains negligible on the whole time window. By Poisson summation the full Gaussian has a reciprocal-periodic sum of Gaussians centred at $k_*$ modulo periods, of width $1/\sigma$ and prefactor proportional to $\sigma^2$. Use a cell with $k_*$ in its interior. Only the principal copy inside a small rectangle about $k_*$ is needed through exponentially small errors.

On this rectangle $\theta$ is analytic in a complex neighbourhood and even in horizontal momentum $k_x$. It has $\partial_{k_x}\theta(0,k_y)=0$. For a sufficiently small imaginary shift $-i\delta$ of $k_x$, uniformly on the rectangle,
$$
 |\operatorname{Im}\theta(k_x-i\delta,k_y)|
 \le C_1 \delta (|k_x|+\delta).
$$
This follows by the transverse second derivative bound and reality on real momenta. At a location with $x\le -R/2+O(1)$, move the horizontal integral to that line. The two end segments are exponentially small for a sufficiently small fixed $\delta$, by the Gaussian at their real endpoints. The horizontal exponential of the shifted integral has upper bound
$$
 \exp\left[-\delta R/2+O(\delta)+\sigma^2\delta^2/2
    -\sigma^2 k_x^2/2+C_0 C_1 R\delta(|k_x|+\delta)\right].
$$
Completing the square leaves $-\delta R/2+O(R\delta^2)+O(\delta)$ in the exponent. Fix $\delta$ small enough. The remaining multiplier $1/\sin\theta$ is bounded. This proves exponential suppression of $U_n$ near every link in that half-plane. The same proof applies to the conjugate Gaussian. Everywhere else $\sup|U_n|$ is at most polynomial in $R$ by the original real-frequency estimate.

**Long waves.** Instead use $k_0=R^{-1/4}$, $\sigma=R^{3/4}$, with the same launch cutoff. Take a rectangle of width a small fixed fraction of $k_0$. The analytic continuation on that scale has $|1/\sin\theta|=O(1/k_0)$ and a second derivative bound $O(1/k_0)$ by the quadratic minimum of $\lambda$. The Gaussian outside the rectangle costs $e^{-c_2 R}$ up to polynomials. Put $\delta=\delta_0 R^{-1/2}$. In the exponent the negative term is $-\delta_0\sqrt R/2$, the Gaussian growth is $\delta_0^2\sqrt R/2$, and the remaining positive terms after completing the square are $O(R^{1/4}+1)$. The end segments and the launch cutoff also obey a stretched exponential bound. This establishes a long-wave exclusion on a beam with many wavelengths across it.

## 2. Control of every charged departure

Let $x_i$ denote the horizontal coordinate of owner $i$. On a word put
$$
 W=\sum_{i\text{ different from the upper}} e^{\mu(x_i+R)},\qquad \mu>0 .
$$
Each exchange preserves $K$. Free field steps and the charge-diagonal phases leave $W$ fixed. An exchange moves a weight only when one endpoint carries the upper and the other carries a different stock. The bond length is $1/\sqrt3$. For that term with initial occupied endpoint $i$ the magnitude of the change is at most $(e^{\mu/\sqrt3}-1)e^{\mu(x_i+R)}$. The off-diagonal exchange coefficient has magnitude $1/2$ and the electric shift is unitary. Each owner has three neighbours. Bounding each pair of word amplitudes by twice the product inequality gives the quadratic form bound
$$
 |\langle i[H,W]\rangle|\le
 c_\mu\langle W\rangle,\qquad
 c_\mu=\tfrac32(e^{\mu/\sqrt3}-1).
$$
One can cap each weight first and increase the cap. The same bounds then hold and monotone convergence removes it. The proof allows arbitrary unit phases on the hops. At every intermediate exposure the probability of any non-background stock at $x>-R/2$ is therefore at most a constant times
$$
 e^{-\mu R/2+c_\mu L}.
$$
For $\mu=1$, $c_\mu/4<1/2$. The norm outside the good support is bounded by the square root of this probability. This argument does not postselect histories or impose a reflecting boundary on the source.

## 3. Remove the free illumination before comparing the source

Use a frame displaced by the **freely propagated** pilot. This removes the illumination from the incoming preparation and through each free step. By the [exchange phase calibration](../../README.md#why-the-pilot-readings-suffice), a seam write $q$ acquires the scalar phase $\pm qU_{n,e}/\kappa$ per unit amplitude in this frame, with $|q|\le4$ and $\kappa=18$. The sign convention is immaterial to the bound. The incident loops are transverse. The longitudinal prices have no extra pilot term. No field mean or field fluctuation is assumed small in the unilluminated source trial.

At most $3K$ edges can act on any material word. The sum of norms of the off-diagonal blocks in a row or column of the pilot derivative of the generator is bounded by $6K\sup|U_n|/\kappa$. On columns supported in $x\le -R/2$ all the acting links are in the exponentially small region of section 1, up to bounded offsets. The same small bound applies to the restricted row sums since any contributing matrix element comes from such a column. Thus on the evolving material and field vector the derivative has exponentially small norm. The complement has polynomial operator bound times exponentially small vector norm by section 2. This also works after purifying a mixture.

Duhamel's formula integrates the derivative over total exposure $L$. The propagators on either side are unitary. The resulting polynomial factor does not change the type of decay. Integrating over a bounded interval of pilot amplitudes gives the finite comparison. In particular, after undoing the known free displacement even a bounded joint detector sees exponentially little difference between the illuminated and unilluminated outputs.

For an unbounded magnetic mean use the field recurrence. The terminal magnetic operator equals the freely propagated initial operator plus the sum of all propagated electric writes, each expressed as an integral of the current during its material exposure. The impulse coefficient of any link at a unit face is bounded by $2/\sqrt3$ from the [free mode bound](../all_contacts/README.md#finite-error-on-the-full-contact-program). The weighted current has operator norm at most $6K$ times that coefficient, since its matrix elements are the same off-diagonal hops multiplied by the signed write. Its explicit pilot derivative obeys the same localization as the Hamiltonian derivative with one more factor of at most four times the impulse coefficient. Its implicit derivative through the evolving vector is controlled by Duhamel's bound. Integration over $L$ therefore leaves the same exponential estimate for the **mean** after subtraction of the known free pilot. The first variation in source exposure at zero used in the replay obeys it directly from the current integral on the unperturbed input.

## 4. The transmitted packet remains observable

The detector at $x=0,y=\sqrt3 R$ is on the forward beam. Set $v=\partial_{k_y}\theta(k_*)$ and take the nearest integer $n$ to $\sqrt3 R/v$. For either family this lies inside the specified window for large $R$. In the inverse transform of $-B=C^\top C f_n$, rescale $k-k_*=z/\sigma$ and split the sine into its two exponentials. For the forward term the linear phase tends to zero. At fixed carrier the quadratic phase has a finite real symmetric matrix as its limit and the higher terms tend to zero on bounded $z$. For the long waves even the quadratic phase is $O(R/(k_0\sigma^2))=o(1)$. The Gaussian integral is nonzero since the determinant of $I+iM$ for a real symmetric matrix $M$ cannot vanish. The backward term has a nonstationary vertical phase of size $R/\sigma\to\infty$ and vanishes by integration by parts on bounded $z$ followed by a Gaussian tail estimate. The multiplier $\lambda/\sin\theta$ is asymptotically constant relative to its central value on the packet, with central magnitude bounded below by a positive constant times $k_0$. Therefore the direct trace norm is bounded below by an inverse polynomial. The timing moment and angular estimator divide only by such quantities and use at most polynomial weights. They inherit the suppression.

A threshold at a vanishing input or a source-dependent clock calibration can evade this last inference. Neither is the stated experiment. The argument concerns a coherent signed probe on the free regular chart with a fixed finite number of non-background stocks and an initially empty beam corridor. It does not bound a material medium, a changing chart, a different vacuum or another relation between the paired comparisons and proper time.
