# Joint measurement of energy and a time with finitely many possible delays

**[PC-002182](https://openrsi.foundation/openrsi-physics/commons/p/PC-002182/) · 2a · solution for a class of event-time observables.** Suppose two equally probable paths add different delays. For the target that reports just a date, the sharp constant in the product of energy and time inaccuracies is half the de Gennes constant, about **0.295053062475**. It is independent of the separation as long as the two delays differ. If the apparatus must preserve a path label as well, the constant is **1/2**. The distinction concerns which readings are being compared.

We give the whole finite error region for arbitrary finite delay laws, the optimal product for the equal pair, the effect of a missing or unreliable label and [which apparatus attains the result](POINTER.md). The [repair experiment](README.md) measures discrete count differences. This page assumes a calibrated quantum clock.

## Target and earlier work

Let energy be multiplication by $u$ on $L^2(\mathbb R_+,du)$ with optional constant channel multiplicity. Write $F_0$ for the Fourier time measurement after zero extension, with kernel $e^{-itu/\hbar}/\sqrt{2\pi\hbar}$. Its density is the squared norm of this amplitude in the channel space. This includes the free particle at the origin with Kijowski time, by the unitary substitution $p_\pm=\pm\sqrt{2mu}$ with amplitudes $\sqrt{m/|p_\pm|}\,\psi(p_\pm)$ for the two directions. The target time law is the ideal law convolved with $\nu=\sum_{j=1}^n p_j\delta_{d_j}$ for distinct delays and positive weights summing to one. Common shifts are immaterial. This is a normalized covariant POVM for the same semibounded Hamiltonian.

For a single joint POVM use the two separate suprema over input states of the quadratic Wasserstein distances from the ideal energy and the specified time target. Denote budgets by $e,\tau$. The squared distance is the infimum of mean squared displacement over all couplings, including when individual moments are infinite. In particular a coupling can rematch observations if the target discarded their labels.

[Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/2998) treated the canonical half-line pair and the effect of Gaussian smearing. Our starting theorem is [Chen, §6, equation (10)](https://github.com/bochencs/pc2182-energy-event-time-joint-measurement-uncertainty/blob/e881c7c5aea6ee23182d0b0252ad2a5189ff5ba3/paper/stationary.tex). A finite pair is feasible exactly when there is a real nonnegative normalized $f\in H^1(\mathbb R)$ with

$$
 e\ge\hbar\|f'\|_2,\qquad \tau\ge W_2(f^2dt,\nu).
$$

The localization hypothesis holds by dilation of a smooth packet supported on positive energies. Chen also proves attainment for purely atomic noise. We use his reduction to evaluate the optimization, including the shape of the best pointer. A derivation for retained labels is given [separately](POINTER.md). Adding constant shifts independently to the two achieved outputs can enlarge either error continuously to any larger value, since the noise laws have finite second moments. Thus the upper set of budgets describes actual finite error pairs as well.

## The complete region by one-dimensional ground energies

At each scale $\ell>0$ put $z_j=d_j/\ell$ and let

$$
 V_p(\ell)=\max_{b\in\mathbb R^n}
 \left[\sum_j p_j b_j+
 \lambda_0\!\left(-\partial_x^2+\min_j\{(x-z_j)^2-b_j\}\right)\right],
$$

where $\lambda_0$ is the lowest eigenvalue on the line. In the equal pair case its value depends on the delay separation in units of the trial time scale. Set one $b_j$ to zero to remove the common shift. Then the **necessary and sufficient tests** and the optimal dimensionless product are

$$
 \ell^2 e^2/\hbar^2+\tau^2/\ell^2\ \ge\ V_p(\ell)\quad(\ell>0),
 \qquad c_p=\frac12\inf_{\ell>0}V_p(\ell).
$$

**Proof.** Scale the candidate time amplitude to $g(x)=\sqrt{\ell} f(\ell x)$. Any coupling to the atoms pays at least the displayed minimum potential integrated against $g^2$, plus the weighted shifts. Adding $\|g'\|^2$ proves the lower bound. The potential is continuous and grows quadratically. The normalized ground state is unique up to sign and can be taken strictly positive by the one-dimensional ground state theorem.

Normalize $\max b_j=0$. Testing a Gaussian at a zero-shift well bounds the eigenvalue above by one. Since every $p_j>0$, the objective tends to minus infinity if any other shift tends to minus infinity. Bounded changes of the potential bound the change of the eigenvalue in sup norm, so the maximum exists. At the maximum the derivative with respect to $b_j$ is $p_j$ minus the ground state probability of the region where well $j$ wins. Indeed ties occur only at finitely many points. Rayleigh upper and lower bounds with the old and new ground states give this derivative by dominated convergence and convergence in norm of the ground states under bounded perturbations. All derivatives vanish since the common shift leaves the objective unchanged. Thus each region has exactly the required mass. Sending each point to the winning atom attains the bound.

Squared budgets form a closed convex upper set by mixing POVMs and convexity of squared transport cost. For closedness in the scalar formula use the uniform second-moment bound from the distance to $\nu$, local compactness in $L^2$ from bounded $H^1$ norm, and lower semicontinuity. Every separating normal can be taken nonnegative. The axis tests add nothing since either error separately approaches zero by spreading a packet or smoothing the atoms. This proves sufficiency. Minimizing the weighted sum over scale gives twice the dimensionless product. The infima over scale and apparatus commute.

The potential is piecewise quadratic. Adjust the intersections until the probabilities under **one** normalized ground state are the desired weights. The coupling then has the correct frequencies for all delays. A minimization over unconstrained wells alone can give the wrong answer.

## The equal pair has an exact constant

Subtract the midpoint. The target offsets are now $\pm a$ with $a>0$. Write $\xi=a/\ell$. At equal weights the two unshifted wells suffice because their common ground state is even. Their minimum is $(|x|-\xi)^2$. Restriction to the right half-line and renormalization gives the ground state of

$$
 -u''+(x-\xi)^2u=\mu(\xi)u,\quad x>0,\quad u'(0)=0 .
$$

Thus $V_{1/2}(\ell)=\mu(a/\ell)$. This is the [de Gennes oscillator](https://www.math.sciences.univ-nantes.fr/~nicoleau/DTNGroundStateSoumis.pdf). Its spectral minimum $\Theta_0$ gives

$$
 \inf_M e\tau/\hbar=\Theta_0/2,\qquad
 0.29505306247510<\Theta_0/2<0.29505306247514.
$$

For completeness, take the positive normalized ground state $u$. Differentiating the simple eigenvalue gives $-2\int(x-\xi)u^2dx$. Multiplying the differential equation by $u'$ and integrating gives the identity

$$\mu'(\xi)=(\xi^2-\mu(\xi))u(0)^2.$$

The simple eigenvalue varies smoothly since the perturbation is linear in $x$ plus a constant on a common oscillator domain. At zero $\mu=1$. For $\xi>0$ the restriction of the shifted Gaussian has Rayleigh quotient strictly below one by the boundary term. Hence $\xi^2-\mu$ has a zero in $(0,1)$, and at every such zero its derivative is $2\xi>0$. There is exactly one, $\xi_*$, and $\Theta_0=\xi_*^2$. At the optimum scale $\ell=a/\xi_*$ the two weighted error terms must be equal or changing scale for the same apparatus would reduce the weighted sum below its global minimum. The attaining errors are

$$
 e=\frac{\hbar\Theta_0}{\sqrt2\,a},\qquad \tau=\frac{a}{\sqrt2}.
$$

**Controls.** At $a=0$ the oscillator is centred and the constant is $1/2$. The two-date optimum escapes to infinite energy error as $a$ tends to zero. With a Gaussian target of the same variance $a^2$, the Gaussian amplitude realizes $\tau=0$ and $e=\hbar/(2a)$. Variance alone cannot select the apparatus.

**Which weights help?** At fixed separation and scale, $V_p$ for weights $(p,1-p)$ is convex in $p$ as a supremum of affine functions. It is symmetric and strictly convex on the interior. Equality on a chord would make an optimizer at an interior point optimal at both ends. The derivative test would then give two different masses to its first well. The endpoint value one follows from the single oscillator and strict inequality inside follows also by mixing two translated Gaussian densities. Their square root has strictly smaller derivative norm than the weighted root mean square because their logarithmic slopes differ everywhere, while the mixture coupling pays at most the average transport cost. This gives strict increase away from $1/2$. It persists after taking the minimum over scale by using the minimizing scale for the more biased weights. For an interior weight this scale exists by Chen's atomic attainment result and the positive finite errors of an optimizer. The endpoint is handled by the strict trial bound. Thus a symmetric reporting mistake and its complement give the same constant, with the least demanding case at a completely uninformative bit.

## Missing labels

Now extend the time output by a finite classical label. Require transport to preserve that label, giving mismatches infinite cost. Each class $r$ has input-independent probability $w_r$ and a target delay distribution $\nu_r$. [The labelled reduction](POINTER.md) gives the weighted sum of the class objectives at a **common** scale. One may still read energy without a label.

For a balanced pair, keep the true path with probability $q$ and otherwise record an erasure. Each known class has a single delay, and the erased class has the original equal pair. Thus all the finite budget tests above hold with right side

$$
 q+(1-q)\mu(a/\ell),\qquad
 c(q)=\frac{q+(1-q)\Theta_0}{2}.
$$

The minimum is attained, including at both ends. In particular one half of the labels retained gives $c$ about $0.39752653$. If instead every reported bit is kept but is flipped independently with probability $r$, the two conditional laws are mirror images with weights $(r,1-r)$. The answer is precisely the biased two-well problem above. A known deterministic inversion costs no information.

These are target laws including a flag. A different demand would be to use a hidden physical path chosen by someone else in every run and score the actual pathwise error even when the report omits it. The unmarked Wasserstein objective in the original question compares marginal distributions.

## Reproducing the constant without a floating-point eigensolver

Run **python3 -IBS bound.py**. The [rational calculation](bound.py) brackets $\xi_*$ between 0.76818365313916 and 0.76818365313917. It uses the equation at a putative stationary point,

$$ y''=x(x-2\xi)y,\qquad y(0)=1,\qquad y'(0)=0.$$

At the lower test value both $y(8)$ and $y'(8)$ are positive. At the upper one both are negative. To justify the bracket, no zero is possible before $2\xi$ at either test value. Comparison with $\cos(\xi x)$ gives positivity since $2\xi^2<\pi/2$. After $2\xi$ any first zero leads to a negative and decreasing solution. Relative to the true positive decaying solution $u_*$ the Wronskian $y'u_*-yu_*'$ has derivative $2x(\xi_*-\xi)yu_*$. A smaller parameter cannot cross zero. A larger parameter while positive cannot have positive derivative at 8 because $u_*'(8)<0$.

For the series terms $B_n$ evaluated at $R=8$,

$$ n(n-1) B_n=R^4 B_{n-4}-2\xi R^3 B_{n-3},\qquad n\ge4.$$

The program stores $n! b^n B_n$ as an integer for $\xi=a/b$. Past $N=280$, each group of four further terms is at most one tenth the previous group's maximum in absolute value. If the last retained maximum is $M$, the value and the scaled derivative tails are bounded by $4M/9$ and $M(4N/9+160/81)$ respectively. Both sign margins exceed these bounds. The numerical evidence checks the enclosure. The variational and measurement statements are analytical.
