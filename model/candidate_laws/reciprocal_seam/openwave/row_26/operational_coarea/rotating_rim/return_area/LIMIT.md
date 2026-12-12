# One closed seam removes one optical area unit in the regular limit

An observer can predict the comparison over the whole sphere from two signed circulation launches beside the **open** contact. In the regular limit the result for joining its two faces is **one lost optical area unit**. Reversing the order of limits gives zero. Both statements concern a difference of angular mode readings. The total assigned c2 corner weight stays fixed.

[Design](DESIGN.md) · [Timed return and trace replay](pulse.py) · [Finite records](pulses.json) · [Rotating the address](../README.md)

## What is calibrated

On each enrolled chart let $C$ be the oriented seam-by-face matrix, $M$ the diagonal c2 face weights, and

$$
 H=M^{-1/2} C^\top C M^{-1/2},\qquad
 R=(H+sI)^{-1},\qquad s>0 .
$$

Here $s$ is a filter width. A field mode of stiffness $\lambda$ has phase advance $\theta$ with $2(1-\cos\theta)=h^2\lambda$, $h=1/3$. The index of the field advance counts the receiver's local comparisons, paired by the declared schedule. The width is chosen in analysis and never drives the field. For an ordinary face pitch of one, a triangular lattice cell has developed area $\sqrt3/2$ and the long-wave stiffness is $(3/2)|k|^2$ in orthonormal wave numbers. The density per face per unit stiffness at zero is therefore

$$
 \rho=\frac{\sqrt3/2}{4\pi(3/2)}=\frac{1}{4\pi\sqrt3}.
$$

The weight $s/(\lambda+s)^2$ integrates to one on the positive half-line. Thus $s\,\operatorname{tr}R^2/\rho$ counts regular-face equivalents in the long-wave limit per large patch. On compact charts compare two connected enrollments. Their common constant mode cancels. Write $\mathcal L$ for the open value minus the joined value. This is a spectral area of a two-dimensional optical chart in the stated pitch and clock calibration. The calibration does not identify a proper area at fixed three-volume, an entropy per proper area or a gravitational clock lapse.

## From two returns to the trace difference

For the selected seam let $e$ be its unit coordinate and $d=M^{-1/2}C^\top e$. Both incident faces have unit weight. Set $g=d^\top R d$. It is positive. The joining comparison assumes the two old face values must agree and their weights add. In normalized coordinates the surviving space is $d^\perp$. Using the lifted closed inverse $R_{\rm j}=R-Rdd^\top R/g$ gives

$$
 \operatorname{tr}(R-R_{\rm j})=-g'/g,\qquad
 \mathcal L=\frac{s}{\rho}\operatorname{tr}(R^2-R_{\rm j}^2)
            =\frac{s}{\rho}(\log g)'' .
$$

Primes here mean derivatives in $s$. The embedding is independent of $s$, so $R_{\rm j}'=-R_{\rm j}^2$ even though the lifted inverse vanishes along the removed coordinate. The trace is taken on each chart with its actual number of independent modes.

For the local test launch the two oriented unit electric loops separately at zero magnetic reading. Add their seam returns with the signs of the seam in the two loops. The resulting history is $U_t=d^\top P_t(H)d$ because the two incident weights are one. In fact c2 gives $P_0=1$, $P_1=1-h^2\lambda$ and $P_{t+1}=(2-h^2\lambda)P_t-P_{t-1}$. Thus

$$
 P_t(\lambda)=\frac{\cos((t+1/2)\theta)}{\cos(\theta/2)},\quad
 U(z)=\sum_{t\ge0}U_t z^t,\quad
 s=\frac{(1-z)^2}{h^2z},\quad g=\frac{h^2z}{1-z}U(z),\quad 0<z<1.
$$

For the independent whole-chart check launch each face loop on a separate copy and sum the magnetic readings on the launch faces. On each mode the return is $-h\lambda\sin(t\theta)/\sin\theta$, zero at $\lambda=0$. Its generating function is $-\lambda/[h(\lambda+s)]$. If $b(z)$ is the difference of the two summed series, then $hb=-1+s\operatorname{tr}(R-R_{\rm j})$ since the join removes one coordinate. The observed loss is $[(1+hb)/s-h\,db/ds]/\rho$. These are the two [pulse calculations](pulse.py). Neither requires fitting individual frequencies.

## Plane calculation

Take lattice Fourier variables $(u,v)$ in $[-\pi,\pi]^2$. With the normalized measure $d\mu=du\,dv/(2\pi)^2$,

$$
 \lambda=6-2\cos u-2\cos v-2\cos(u-v),\qquad
 G(s)=\int\frac{d\mu}{\lambda+s}.
$$

The three bond symbols have squared moduli $2-2\cos u$, $2-2\cos v$, $2-2\cos(u-v)$. Their contributions to the integral defining $g$ are equal by lattice symmetry and their sum is $\lambda$. In particular the normalization for a **single** seam gives

$$
 g(s)=\frac{1-sG(s)}{3}.
$$

Near the sole zero, $\lambda=Q+O(|(u,v)|^4)$ with $Q=2(u^2-uv+v^2)$. The matrix of $Q$ has determinant three. On a fixed small ellipse $Q<\delta$, integrating any function of $Q$ therefore uses $\rho\,dQ$. After replacing $\lambda$ by $Q$, the errors in the integrands $(\lambda+s)^{-j}$ for $j=1,2,3$ are bounded by a constant times $Q^2/(Q+s)^{j+1}$, by comparability and the mean-value theorem. The complement is bounded away from zero. Integrating these bounds gives, as $s\downarrow0$,

$$
 G=\rho\log(1/s)+O(1),\qquad
 G'=-\rho/s+O(\log(1/s)),\qquad
 G''=\rho/s^2+O(1/s).
$$

Consequently $g\to1/3$, $g'=O(\log(1/s))$ and $g''=-(2G'+sG'')/3=\rho/(3s)+O(\log(1/s))$. The square of the first logarithmic derivative contributes only $O(s\log^2(1/s))$ to the area. Hence

$$
 \boxed{\mathcal L_{\rm plane}(s)=1+O\!\left(s\log^2(1/s)\right).}
$$

For a numerical scale, integrating over $v$ first gives $G=\pi^{-1}\int_0^\pi [(s+6-2\cos u)^2-16\cos^2(u/2)]^{-1/2}\,du$. Evaluating it and its first two derivatives gives the following approximate plane values. The two finite columns use the first priority contact on each fully enrolled [control](pulses.json).

| $z$ | Plane | Observer 59, Level 1 | Observer 22, Level 2 |
|---:|---:|---:|---:|
| 0.7 | 0.956004 | 0.956401 | 1.005703 |
| 0.8 | 0.939161 | 0.759080 | 0.989967 |
| 0.9 | 0.954299 | 0.299774 | 0.727484 |

As an independent numerical check, averaging $(2-2\cos u)/(\lambda+s)^j$ for $j=1,2,3$ on the uniform $1024\times1024$ Fourier grid gives $g,-g',g''/2$ by quadrature. The resulting losses agree with the three plane values before display rounding to within $10^{-12}$. The plane value at $z=0.99$ is about 0.997411. None of these illustrations estimates the asymptotic remainder on an archived sphere.

## Finite records and the order of limits

On a fixed connected finite sphere, $d$ is perpendicular to the constant mode $M^{1/2}\mathbf1$. The finite sum for $g$ thus extends analytically to $s=0$ and $g(0)>0$. The loss tends to **zero** if the width is narrowed first. For the regular limit first grow the radius of a triangular neighbourhood around the open seam at fixed $s$. The following bounds also allow an explicit simultaneous sequence.

The c2 spectral bound $0\le\lambda\le9$ gives $0\le\theta\le\pi/3$, so $|U_t|\le4/\sqrt3$ since $\|d\|^2=2$. The magnetic trace on $F$ faces has magnitude at most $2\sqrt3 F$ at every mark, since $h\lambda/\sin\theta=\sqrt\lambda/\cos(\theta/2)$ for $\lambda>0$. For either series, suppose the coefficients have absolute bound $A$, the marks $0,\ldots,N$ are retained, and each recorded coefficient has error at most $\epsilon$. For $j=0,1,2$ the error in the $j$th derivative with respect to $z$ is bounded by

$$
 \epsilon\,\frac{j!}{(1-z)^{j+1}}+
 A\sum_{i=0}^j {j\choose i}
 (N+1)_{\underline i} z^{N+1-i}\frac{(j-i)!}{(1-z)^{j-i+1}} .
$$

The falling factorial comes from differentiating the tail $z^{N+1}/(1-z)$. The local polynomial $P_t(H)$ samples only paths of at most $t$ nearest-neighbour steps. When the incident faces and their radius-$N+1$ neighbourhood are regular and embedded in one triangular patch, the first $N+1$ local coefficients agree exactly with the plane. The same bound then compares the recorded polynomial directly to the **infinite plane series**, without an estimate on the unseen part of the sphere. At fixed $z$ the tail and its derivatives tend to zero.

For an explicit sequence take integers $n\ge2$ and put

$$
 z=1-1/n,\qquad s=9/[n(n-1)],\qquad N=n^2.
$$

On the [fully enrolled refinements](../../../vacuum_release/mesh_limit/README.md#independent-computation) take $K$ to be the smallest power of two at least $12(N+2)$ pitches per original icosahedron edge. Select adjacent face centres within two steps of the barycentre of one original triangle. Their barycentric lattice coordinates all exceed $N+1$, so the required patch fits. The open face count is $10K^2+2=O(n^4)$. Require error at most $n^{-10}$ in each individual launch reading. This is a sufficient precision choice for a sequence of simulated means.

* For the local series the errors in $U^{(j)}(z)$ are $O(n^{j+1}n^{-10}+n^{2j+1}e^{-n})$. Multiplying by $h^2z/(1-z)$ and converting derivatives with $1/s'(z)=O(n)$ and $s''(z)=O(1)$ gives errors $O(n^{-8}),O(n^{-6}),O(n^{-4})$ in $g,g',g''$ respectively. The exponentially small terms fit in those bounds. Since $g$ stays away from zero and the plane derivatives obey the estimates above, substitution in $s(\log g)''/\rho$ changes the answer by $o(1)$.
* For the whole trace difference take $A\le4\sqrt3 F$ and $\epsilon\le2Fn^{-10}$. The accumulated error in $(1+hb)/s-h\,db/ds$ is $O(Fn^3n^{-10}+Fn^4e^{-n})=o(1)$. Thus the independent finite trace check converges to the same result. The constant term in this formula presumes one fewer coordinate.

This proves a limit using finite histories of increasing precision. The fixed window of 448 advances and the count scale in the small-sphere replay are separate numerical settings. No convergence at fixed precision or trial count is implied.

## Controls and scope

For two simultaneous joins in disjoint ordinary patches put the two columns in $D=[d_1,d_2]$. The constraints are independent. The same inverse on their common orthogonal complement subtracts $RD(D^\top RD)^{-1}D^\top R$. Taking its trace and using the logarithmic derivative of the determinant gives loss $s(\log\det(D^\top RD))''/\rho$. Choose the two patches deep inside distinct original triangles with separation greater than $2N+2$. The off-diagonal return coefficients through $N$ are zero by propagation distance. Their remaining tails have the same absolute bounds by Cauchy–Schwarz. Both diagonal entries converge with the derivative bounds above and the limiting matrix is nonsingular. The loss tends to **two**. Leaving the chart unchanged gives identically zero. Changing only the sharp stocks with identical additive field histories subtracted leaves the free c2 impulse response unchanged.

Closing any one of the three equivalent regular contacts gives the same leading unit loss. Varying their probabilities at fixed count therefore makes **no first-order change in that limiting total**. This differs from the [marked corner comparison](../README.md#a-positive-balance-on-every-change), which singles out a direction relative to the offered vacancy. Establishing which comparison measures the proper boundary of the same fixed-volume region needs independent geometric information. The regular construction makes no claim about the typical neighbourhood of a random enrolled contact or the sign of a gravitational response.
