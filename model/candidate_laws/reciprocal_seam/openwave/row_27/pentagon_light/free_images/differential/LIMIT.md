# A delayed component fixed by the angle deficit

Use the [two developments](../LIMIT.md), $c=1/\sqrt6$ and the ordinary area per site $d=\sqrt3/2$. The following argument applies through the time when the wave can reach the tip and return. It gives a signed prediction for the [time-integrated receiver comparison](NOTE.md). The peak locations of the filtered finite pulse are a separate numerical check.

## Integrating the field records

Write $D=-L/9$ for the positive wave operator, where $L$ is the [area-weighted generator](../../../../row_26/vacuum_release/mesh_limit/LIMIT.md#1-a-uniform-estimate-on-every-finite-sphere). Put $S_0=0$, $S_1=I$, $S_{n+1}=(2I-D)S_n-S_{n-1}$. For a unit circulation at $y$ and a receiver $x\ne y$, the magnetic signal is $B_n=-3[DS_n]_{xy}$. Hence

$$
 I_n=\frac1{3d}\sum_{j=1}^{n-1}(n-j)B_j=\frac{[S_n]_{xy}}d.
$$

Indeed $-DS_j$ is the second difference of $S$. Summing twice recovers $S_n-nI$ before taking the off-diagonal entry. [Primitive.lean](Primitive.lean) proves the two summations in any ring. Linear combinations give the same identity for the cone minus both regular images.

## Temporal smoothing allows point contacts

Take the developed pole distance $R=\rho\to\infty$ with fixed $b/r$ and $R/K\to0$, where $K$ counts pitches per parent edge. Use the rescaled time $t=n/R$. For every compactly supported $C^2$ weight $w$ on positive times, $\sum_n w(n/R) I_n$ tends to the continuum sine kernel paired with $w$. Here is a proof for the actual single-site records.

Let $\mu_R$ be the $x,y$ spectral measure of $R^2D$ times $R^2/d$. Both endpoints are regular, so symmetrizing by the area matrix does not change this entry. Its Laplace transforms converge to the heat kernel of $c^2\Delta$ by the [local heat limit](../../../../row_26/vacuum_release/mesh_limit/LIMIT.md#3-identify-the-local-limit) with heat time divided by nine. On $[0,H]$ for $H\ge1$ the total variation is at most $CH$, by Cauchy–Schwarz on the two diagonal measures and the diagonal heat estimate at rescaled time $1/H$. These bounds and uniqueness of the Laplace transform imply vague convergence. In detail, restrict to compact intervals, extract a weakly convergent subsequence on continuous functions of compact support and bound exponential tails on dyadic intervals. Every subsequential limit then has the same Laplace transform.

For $\lambda$ in the support set $\cos\omega=1-\lambda/(2R^2)$. The spectral multiplier against $\mu_R$ is

$$
 R^{-2}\sum_n w(n/R)\frac{\sin(n\omega)}{\sin\omega}
 \longrightarrow \int w(t)\frac{\sin(t\sqrt\lambda)}{\sqrt\lambda}\,dt
$$

locally uniformly including zero by Riemann sums. The finite spectrum has $0\le\lambda/R^2\le4/3$. Both $\sin\omega$ and $|1-e^{i\omega}|$ are therefore comparable with $\sqrt\lambda/R$. Two summations by parts in the numerator use $\sum|\Delta^2 w(n/R)|=O(R^{-1})$, giving a multiplier bound $C\lambda^{-3/2}$ for $\lambda\ge1$. The dyadic tail against $\mu_R$ tends uniformly to zero. This proves the claim without a spatial smoothing assumption.

## The two images and the remainder

Set $p=6/5$, $\theta=\arctan(\sqrt3 b/(2r-b))$, $\delta=\pi-2\theta$. In rescaled units both radii are one. For the regular heat kernel use the [angular expansion](../../../../row_26/vacuum_release/cone/README.md#the-smooth-correction). In the two-image range $2\pi/p-\pi<\delta<\pi$ the periodic delta comb selects **two** angles $\delta,\delta-2\pi/p$. The second part of the Bessel integral is unchanged. Its weight is

$$
 W(u)=-\frac p{2\pi}\sum_{\pm}
 \frac{\sin(p(\pi\pm\delta))}{\cosh(pu)-\cos(p(\pi\pm\delta))}.
$$

Thus the heat kernel is the sum of the ordinary kernels at $L_+/R,L_-/R$ and the integral of the ordinary kernel at $2\cosh(u/2)$ against $W(u)\,du$. The same identity holds for the temporally tested sine kernels. Indeed the planar spectral density at distance $a$ is $J_0(a\sqrt\lambda/c)/(4\pi c^2)$ by polar Fourier integration. It is bounded uniformly in $a$. Since $W$ is integrable, these same two terms and the angular integral of measures have the required heat transform. Uniqueness and the temporal decay just proved give the wave identity. The [tests](test_compare.py) compare the angular heat identity to a direct Bessel series.

The ordinary [sine kernel](../LIMIT.md#why-two-signals-and-why-the-split-is-measurable) is $\mathbf1_{ct>a}/(2\pi c\sqrt{c^2t^2-a^2})$. After subtracting the ordinary images exactly, the result vanishes for $ct<2$. For $ct>2$ let $A=\sqrt{(ct/2)^2-1}$ and substitute $\sinh(u/2)=A\sin v$. The excess is

$$
 H(t)=\frac{1}{2\pi c}\int_0^{\pi/2}
 \frac{W(2\operatorname{arsinh}(A\sin v))}{\sqrt{1+A^2\sin^2v}}\,dv.
$$

Both sines in $W$ are positive in this interval of angles. Hence the onset jumps from zero to $W(0)/(4c)<0$. For unequal radii $a,b$ the angular distance becomes $\sqrt{a^2+b^2+2ab\cosh u}$. The minimum $a+b$ implies an incoming direction toward the pole, by differentiation with respect to the receiving position. This predicts the sign, timing and bearing in the point limit.

Finally use $w(t)=\cos^4(\pi(t-2/c)/0.8)$ inside $|t-2/c|\le0.4$ and zero elsewhere. The signed forecast is $\int w(t)H(t)\,dt$. It depends only on the surveyed angle and the c2 calibration. The proof is asymptotic. It supplies neither a finite pitch error bound nor an identification of the angle deficit with a material mass.
