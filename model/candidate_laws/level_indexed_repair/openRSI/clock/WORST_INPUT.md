# One last contrast test for all clock preparations

**2a · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/).** Ada and Bo can choose one last preparation from their earlier absolute scans. The error in the contrast relation at this input certifies the worst error over **all coherent and mixed inputs** to an explicit additive tolerance. The last preparation needs a mixture of at most two pure inputs, possibly involving every level.

This extends [the two-level error test and exact many-level theorem](https://github.com/FloatingPragma/physics-commons/blob/99bb2a3d915f32cc6b08296a1a65c661c40b4eac/pc-15017/submission/CLOCKS.md). It uses the [two-anchor calibration](TWO_ANCHORS.md) and an adaptive final choice. No flat reference, nonzero visibility floor or lower bound on a clock splitting enters. The number of distinct preparations grows quadratically. Computation and the number of repetitions at each setting are separate costs.

[Exact controls](worst_input.py) · [Original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/21821)

## What to record

On a fixed clock space of dimension $d\ge2$, let $U$ be the independently predicted diagonal relative unitary, and $A,B$ unknown fixed contractions for the signal and reference. Use the [linear fringe model](VISIBILITY.md#records-and-test)

$$
 Q_M(\rho)=|\operatorname{tr}(\rho M)|^2,\quad W=Q_U,\quad R=Q_A-W Q_B .
$$

Ada and Bo retain both absolute squared contrasts. Pool the raw phase scans of each mixture before extracting contrast, preserving the relative phase origin of the components. Keep the same apparatus and loss convention across settings, with no input-dependent selection. Require simultaneous bounds on preparation, drift and reading errors valid through the adaptive choices.

1. Apply [the two-anchor protocol](TWO_ANCHORS.md#measurements) to each instrument with respective absolute errors $\delta_A,\delta_B$. Use its fixed real linear coefficients $c_i(\rho)$ from populations and signed pair coherences. Retain the factor outputs without clipping the final predictions. Put
$$
 \widehat R=\widehat Q_A-W\widehat Q_B,\quad
 E=48(\delta_A+\delta_B)(1+\sqrt2(d-1))^2 .
$$
2. Choose $\rho_*$ of rank at most two with $|\widehat R(\rho_*)|$ within $\gamma$ of the certified global maximum of $|\widehat R|$. The search uses the records already taken. A local optimum without an upper bound does not certify $\gamma$.
3. Test this preparation directly. Let $e_*$ bound $|R(\rho_*)|$, for example the absolute measured residual plus both final squared-reading errors.

Then
$$
 \boxed{\displaystyle \sup_\rho |R(\rho)|\le
 \min\{1,\ e_*+\gamma+2E\}.}
$$
If the predicted maximum itself was certified as $M$, then $M+E$ is at least as tight. The last physical comparison checks that prediction at its most sensitive input. A difference between the directly observed residual and $\widehat R(\rho_*)$ larger than $E$ plus the test errors rejects the calibration assumptions. With $N=2d^2-d$, at most $5N-10$ settings suffice before the last test and **$5N-9$ in total**. At $d=3$, with $\delta_A=\delta_B=10^{-6}$ and $\gamma=0$, the additive term $2E$ is below $0.00282$. The test is informative when its bound beats one. For a squared ratio divide only with an independent positive lower bound on the reference squared contrast.

Indeed the [prediction error](TWO_ANCHORS.md#prediction-and-error) gives $|R-\widehat R|\le E$ uniformly. Transfer to the predicted relation, maximize, and transfer back at the chosen input. If $\epsilon$ bounds both $e_*$ and $\delta_A+\delta_B$, a coarser version for $\gamma=0$ is $(1+96(1+\sqrt2(d-1))^2)\epsilon$. The sharper displayed bound separates calibration precision from actual failure of the contrast relation. The [lower bound on signal settings](TWO_ANCHORS.md#why-this-order-of-growth-and-these-readings-matter) also applies to certifying a zero residual on the exact calibrated response.

## Why two pure components suffice

Each recovered squared contrast is the sum of at most two squares of real linear forms on Hermitian inputs. Indeed the output factors give $(u\cdot c)^2/t$ with $t>0$. Take $u\cdot c/\sqrt t$ for the corresponding real coordinate. Include also the real and imaginary parts of $\operatorname{tr}(\rho U)$. Thus $\widehat R$ depends on at most six real expectations $p_j=\operatorname{tr}(\rho H_j)$, with Hermitian $H_j$. This also holds for the true $R$ by taking $(M+M^\dagger)/2$ and $(M-M^\dagger)/(2i)$ for each contraction.

For any input of rank $r\ge3$ the real space of Hermitian perturbations on its support has dimension $r^2>7$. Choose a nonzero one fixing trace and all six expectations to first order. They are linear, so it fixes them exactly. Its trace is zero and it has both signs. Move until the first eigenvalue on the support reaches zero, then repeat. Thus **every value**, including either extremum, occurs at rank at most two. The physical mixture uses the spectral weights of that input.

## A finite way to certify the search

For algebraic calibration data and $U$ there is an exact search with a fixed number of real coordinates in the optimization. Denote the attainable expectation set by $K$. By compactness, convexity and separation,

$$
 p\in K\quad\Longleftrightarrow\quad
 \text{there is no real }w\text{ with }(w\cdot p)I-\sum_j w_j H_j\text{ positive definite}.
$$

The right side uses strict positivity of the leading principal minors. On $K$ maximize the absolute quartic $|p_1^2+p_2^2-(p_3^2+p_4^2)(p_5^2+p_6^2)|$, padding missing instrument coordinates with zeros. Real quantifier elimination can compare this maximum to any proposed bound using only six $p$ and six $w$ variables in addition to the bound. The number and degrees of the minors grow with $d$.

To prepare a maximizing point $p$, choose a pure image $x\ne p$ if one exists. Extend the ray from $x$ through $p$ to its last point $y$ in $K$. This is a relative boundary point, with a supporting direction whose linear functional is nonconstant on $K$. The ray endpoint and supporting direction can be found by the same membership and eigenvalue tests. Restrict all $H_j$ to the top eigenspace of that supporting combination. Any realization of $y$ is supported there, and the image has smaller affine dimension. Repeat, stopping at a singleton. On returning from the recursion use $p$ as the appropriate mixture of $x$ and $y$. Apply the rank reduction above. This describes a finite construction, without an efficiency claim.

An elementary alternative with a looser constant uses only rational input candidates. Write $\rho=XX^\dagger$ with $X\in\mathbb C^{d\times 2}$ of Frobenius norm one. On the real unit sphere in $4d$ coordinates the predicted residual is polynomial of degree at most eight. Use every nonzero integer vector in $[-k,k]^{4d}$ normalized to unit length, where $k=\lceil\sqrt{108d}\rceil$. Evaluate them **offline** and test just the one with largest absolute prediction. This gives

$$
 \sup_\rho |R(\rho)|\le 2e_*+3E .
$$

To see this, round $k$ times a maximizing unit vector to the nearest integers. The rounding displacement after rescaling is at most $\sqrt d/k$. The angle $\theta$ after normalization is acute with $\sin^2\theta\le1/108$, so $\theta^2\le\tan^2\theta\le1/107$. On the connecting great circle the predicted residual has Fourier modes $0,\pm2,\pm4,\pm6,\pm8$, since opposite points give the same density. Its first derivative at the maximizer vanishes. By Cauchy-Schwarz and Parseval its second derivative has modulus at most $M\sqrt{2(2^4+4^4+6^4+8^4)}<107M$ for $M>0$. Taylor's bound gives at least $M/2$ in absolute value at the rounded point. The case $M=0$ is immediate. This exhaustive grid is large even for small clocks.

## A mixed input can be strictly necessary

The [earlier example](MIXED_BALL.md#why-the-interior-matters) separates the ball and sphere. Here the exact worst input is known even at arbitrarily small nonzero splitting. Use Pauli matrices and the qubit contractions
$$
 U=uI+ivZ,\quad A=u(7I+Y)/8,\quad B=I/2+7Y/32+iX/4,
 \qquad u^2+v^2=1,\quad 4/5\le u<1 .
$$

The operator norm bounds are $u$ and $31/32$. For Bloch coordinates $x,y,z$,

$$
 R=u^2\left(\frac{33}{64}-\frac{x^2}{16}-\frac{33y^2}{1024}\right)
 -v^2z^2\left[\left(\frac12+\frac{7y}{32}\right)^2+\frac{x^2}{16}\right].
$$

This is positive even using separate unit bounds on $|x|,|y|,|z|$. The maximum $33u^2/64$ is unique at the completely mixed input. Every pure input misses it by at least $\min(33u^2/1024,81v^2/1024)>0$. The [replay](worst_input.py) checks the identity and this certificate, runs the adaptive calibration on embedded examples with repeated eigenvalues, and checks the rounding constants. The embedding adds the extra populations to level zero and discards all coherences involving those extra levels. Equivalently extend each matrix by its first diagonal scalar on the extra levels. For ideal calibration the certificate gives $\gamma=0$. The noisy controls check the Gram errors and the prediction at that same input. The replay does not run a general quantifier elimination solver.

Run **python3 -IBS worst_input.py** beside **two_anchors.py**. These are synthetic apparatus controls. A gravitational test still needs the independent prediction of $U$, observed contrasts and controls against other causes of a shift. If a predicted $W$ has a uniform uncertainty, add that uncertainty once to the bound for the chosen nominal $U$, since $Q_B\le1$.
