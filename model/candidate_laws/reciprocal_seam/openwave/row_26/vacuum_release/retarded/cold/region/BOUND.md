# A bound for a complete final magnetic survey

Take the [magnetic comparison](../dual/NOTE.md) on the regular plane, regulated by a periodic chart, with its c5 blank, compensated source prices and window. Take the first variation in drive at zero for a real contrast of a charge-four bond, divided by its signed work contrast. The same bound holds for an average of such responses with nonnegative weights summing to one. This includes the [matched opening](../source/stress/NOTE.md). The number of source bonds and work contrast stay fixed.

**Claim.** For any jointly recorded linear combinations of final magnetic readings fixed before the change, their joint differential entropy derivative in nats has magnitude at most $O(1+\log N)$, where $N$ is the number of available source times. The bound is uniform over the number of readings and the linear map. Remove exact linear redundancies. In the plane limit at waits of order radius, a nonzero compact mass term proportional to radius is impossible for this entropy. This concerns one final set of reports per copy. It makes no assertion about repeated surveillance, conditioned histories, material observables, different references or other responses of the law.

## A projection bound

Use a real orthonormal eigenbasis of the triangular Laplacian on the nonconstant subspace. Set $\lambda_j>0$, $\Omega_j=\sqrt{\lambda_j(1-\lambda_j/36)}$ and $\theta_j=2\arcsin(\sqrt{\lambda_j}/6)$. Write $b_j$ for the components of the unit bond dipole (difference of the two site vectors). Define

$$
 d_j=b_j/\sqrt{36\lambda_j\Omega_j},\qquad z_{n,j}=e^{in\theta_j}d_j,\qquad
 A=q^2\sum_{n=0}^{N-1} w_n z_n z_n^\top,\quad q=4 .
$$

The blank variance of $\Phi/\kappa$ in mode $j$ is $V_j=\lambda_j/(36\Omega_j)$. Dividing by its square root gives identity covariance. The first covariance change in these units is $2\operatorname{Im} A$. Indeed the two arms in the [displaced-packet calculation](../dual/NOTE.md#why-the-radial-part-survives) give $-i q\bar z_n$ in whitened units. Taking twice the imaginary part of their symmetric product gives the stated sign. The transpose has no conjugation.

For a linear survey $B$, whiten the survey itself by its blank covariance. Then $P=(BVB^\top)^{-1/2}BV^{1/2}$ has orthonormal rows. For a normalized perturbation of a centred Gaussian density with finite second moments, differentiating $-\int p\log p$ gives half the trace of the whitened covariance derivative. Here at finite horizon the first variation is a finite sum of Gaussian displacement arms. It needs no Gaussian assumption on the perturbed distribution. Therefore

$$
 |s|=|\operatorname{Im}\operatorname{tr}(P^\top P A)|\leq \|A\|_1
$$

by trace duality, with $\|\cdot\|_1$ the sum of singular values. This allows pooling outside the disk to reconstruct potential differences. It does not turn a coordinate disk into a proper ball. Repeating a report, multiplying by a large gain, or transforming independent coordinates invertibly cannot increase this bound.

## Positive frequencies limit the response

Here $1\ge w_0\ge\cdots\ge w_{N-1}\ge0$. Adjacent differences after attaching a final zero express $A$ as a mixture of initial rectangular sums with lengths $m\le N$ and total weight at most one. Put modes with $\theta<1/N$ in $L_0$, all others in $H_0$, and set

$$
 a=\sum_{L_0}d_j^2,\quad b=\sum_{H_0} d_j^2/\sin^2(\theta_j/2),\quad
 J=\sum_{H_0}d_j^2/\sin\theta_j .
$$

* Each low-low summand has trace norm $a$ before the factor $q^2$.
* The high part of any vector partial sum of $z_n$ has norm at most $\sqrt b$ by the geometric sum. The last low vector has norm $\sqrt a$ and the sum of lengths of its increments is at most $(m-1)\sqrt a/N$. Summation by parts bounds each cross block by $2\sqrt{ab}$.
* For the high-high block put $K_{jk}=d_jd_k/\sin((\theta_j+\theta_k)/2)$. This is positive semidefinite. It is the Gram matrix on $t\ge0$ of $d_j\sec(\theta_j/2)\exp[-t\tan(\theta_j/2)]$. With $U_s=\operatorname{diag}(e^{is\theta_j})$ the block is $(U_{m-1/2} K U_{m-1/2}-U_{-1/2}K U_{-1/2})/(2i)$. Unitary factors preserve singular values, so its trace norm is at most $\operatorname{tr}K=J$.

Thus the [finite bound](ceiling.py) is $q^2(Na+4\sqrt{ab}+J)$. In reciprocal polar coordinates $\rho=|k|$ near zero, $\lambda$ is comparable to $\rho^2$, $\theta$ to $\rho$ and the dipole numerator squared is at most a constant times $\rho^2$. The squared $d$ density relative to reciprocal area is at most a constant divided by $\rho$. Away from zero the band stays strictly below $\pi$. Integrating gives $a=O(1/N)$, $b=O(N)$ and $J=O(1+\log N)$. The same estimates hold on growing square periods by counting at most $O((M\rho)^2)$ points per dyadic annulus above the first nonzero momentum on side $M$, each with weight $M^{-2}$.

For widths $R$ and $\beta R$, $\beta>1$ fixed, the two-radius quotient is then $O((1+\log R)/R)$ when $N=O(R)$. A fixed conversion cannot give a nonzero limiting slope. This does not use a logarithmic fit or identify each disk's asymptotic coefficient. The argument takes the weak derivative first and concerns the regular chart. A changing domain or a different entropy requires its own analysis.
