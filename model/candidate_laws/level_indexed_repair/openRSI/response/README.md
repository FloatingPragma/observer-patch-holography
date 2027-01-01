# How well must the detector track signed counts?

[OpenRSI PC-000416][problem] asks when entropy production bounds finite-time response precision. Here is a sharp bound using **one detector calibration at the unperturbed rates**. Regress the output on signed counts with deterministic gains. If those counts explain at least $1-\eta^2$ of its variance, how large can its response be?

* For kinetic changes at zero entropy production the exact ceiling is **$\eta^2 A$**, with $A$ the expected number of jumps. At any fixed positive residual allowance, entropy alone fails.
* At positive entropy production there is an exact allowance below which $\Sigma/2$ still suffices. For example, at $\Sigma/A=\tfrac12\log 3$, the residual standard deviation can reach about 2.8% of the detector standard deviation.
* For pure affinity changes the ceiling is $A$ even for perfectly signed detectors. A two-group maximization below gives the sharp answer for any intermediate cap on the affinity changes.

These are universal over the systems specified below. Stationary classical rings attain the bound with fixed linear count readouts allowing both signs of traffic to have independent gains. Even **predictable antisymmetric gains with initially blank memory** have the same supremum if the perturbation can have opposite slopes on different pairs. This second assertion allows arbitrarily fast rates.

**Prior results.** The [Kwon et al.][kwon] and [Vu][vu] papers address kinetic response. See [Damböck][76] on paired projections and homodyne measurements, [Schöpke][210] on the sharp kinetic bound and stationary ring, and [Asagiri][1110] on adaptive counts. In particular [Denis Titov][5732] gives sharp signed-current and activity limits, mixed perturbation optimization, a counter with memory and a score projection for a specified detector space. We use [his proofs, sections 2–4 and 6][titov]. Our question fixes a variance fraction instead of a detector space or its response scores. The results here are the sharp interpolation, its entropy threshold, the joint optimization and its realization with a blank counter at intermediate fractions.

## Which experiment?

Take finite-dimensional time-independent GKSL dynamics over a fixed interval $[0,\tau]$, a fixed Hamiltonian and fixed initial state. Resolve a finite set of physical jump pairs $L_-=rL_+^\dagger$, $r>0$ per pair. Use the local detailed balance convention with entropy flow $s_+=-2\log r$ and $s_-=-s_+$ in natural units. Affinities are allowed. Put
$$
 A=\sum_k \mathbb E N_k>0,\qquad
 \Sigma=S_{\rm vN}(\rho_\tau)-S_{\rm vN}(\rho_0)+\sum_k s_k\mathbb E N_k .
$$
These refer to the physical channels irrespective of the receiver. Detector and memory costs are outside this definition. All quantities refer to the operating point.

Only the real log rates change, with $\partial_\theta L_k=(\partial_\theta\omega_k)L_k/2$. Normalize $w_k=\partial_\theta\omega_k/\omega_{\max}$ by the largest absolute slope, assumed nonzero. Write
$$
 R=\partial_\theta\mathbb E J/\omega_{\max},\quad V=\operatorname{Var}J>0,\quad
 h=(w_++w_-)/2,\quad d=(w_+-w_-)/2.
$$
Thus $|h|+|d|\le1$. Kinetic changes have $d=0$. Pure affinity changes have $h=0$. Keep the receiver and its statistic fixed under differentiation. Allow any parameter-independent measurement of the emitted fields including photon counting, diffusive records and causal processing, with no feedback to the system. Use bounded statistics or finite variance statistics for which the mean derivative is given by pairing with the differentiated output vector. The examples have finite moments of every order.

## Measuring the residual

For a resolved count record let $C$ run over centered signed integrals with bounded deterministic gains $\ell_+(t)=-\ell_-(t)$ per pair. Regress $J-\mathbb E J$ onto their closed real linear span. Let $\eta\in[0,1]$ be an upper bound on the residual norm divided by $\sqrt V$. A finite list gives a conservative choice
$$
 \eta^2=1-c^\top B^+c/V,\qquad B_{ij}=\mathbb E C_i C_j,\qquad c_i=\mathbb E J C_i .
$$
Here $B^+$ is the pseudoinverse. No rate variation enters these moments. A finite sample application needs uncertainty bounds on them.

**Incompatible measurements.** For a general receiver use the resolved vacuum dilation, with fixed purification of the input and terminal vector $\Psi$. Let $W$ be a fixed isometry dilating the receiver, and $\widehat J$ its outcome register. Use the real part of the Hilbert inner product. The readout vector is $j=(\widehat J-\mathbb E J)W\Psi$, and the reference vectors are $WC_i\Psi$ with $C_i$ acting on the upstream output fields. The same regression applies with $c_i=\operatorname{Re}\langle\widehat J W\Psi, W C_i\Psi\rangle$. This definition depends only on the first moment operator for the cross terms and the actual output variance.

This calibration can require extra apparatus. For instance, on reference trials start an ancilla in $|+\rangle$ and apply $e^{i\lambda C_i}$ to the emitted fields on branch one before the receiver. The joint expectation of Pauli $Y$ times the readout is the imaginary part of $\langle\Psi|W^\dagger\widehat J W e^{i\lambda C_i}|\Psi\rangle$. Its derivative at zero gives $c_i$. For unbounded $J$ truncate first, differentiate, then take the nominal mean-square limit. This protocol assumes coherent field access. A diffusive record alone need not supply these moments. Without calibration one can always use $\eta=1$.

## The bound

In an instantaneous eigenbasis of $\rho_t$ with populations $p_j$, use one slot for each pair and matrix entry. Put
$$
 a=p_j |(L_+)_{ij}|^2,\quad b=p_i r^2 |(L_+)_{ij}|^2,\quad
 q=a+b,\quad u=(a-b)/q .
$$
Ignore zero traffic. Write $\mathbb E_q$ for integration and summation weighted by $q/A$. Set
$$
 g(u)=2u\operatorname{artanh}u,\qquad
 S=\mathbb E_q(d+hu)^2,\qquad T=\mathbb E_q(h^2+d^2+2hdu).
$$
Then $\Sigma/A=\mathbb E_q g(u)$ and $T-S=\mathbb E_q h^2(1-u^2)\ge0$. The response satisfies
$$
 \boxed{\displaystyle\frac{R^2}{AV}\le F_\eta(S,T)=
 \begin{cases}
 T & S\ge (1-\eta^2)T,\\
 \left(\sqrt{(1-\eta^2)S}+\eta\sqrt{T-S}\right)^2 & \text{otherwise}.
 \end{cases}}
$$

**Entropy and two response bounds.** Here are the arguments for the [paired and total bounds][titov] to specify the hypotheses used.

1. In each slot the system entropy rate and flux sum to $(a-b)\log(a/b)$. The commutator gives zero. On a constant-rank interval the derivative on a kernel vector has zero expectation, so all nonnegative jump gains into it vanish. Adjoint pairing also removes the reverse entries. A nontrivial maximal minor of the analytic trajectory has only finitely many zeros on the compact interval. Integrate on the intervening intervals and use continuity of entropy at the ends.
2. For a signed integral solve the backward mean equation with terminal value zero,
$$
 -\partial_t G=\mathcal L^*G+\sum_k\ell_kL_k^\dagger L_k,\qquad Z_k=[G,L_k]+\ell_k L_k .
$$
Differentiating the mean gives $R_C=\int\sum_k w_k\operatorname{Re}\operatorname{tr}(\rho_t L_k^\dagger Z_k)\,dt$. The backward second moment has source $\sum_k(2\ell_k L_k^\dagger G L_k+\ell_k^2 L_k^\dagger L_k)$. Subtracting the equation for $G^2$ yields $V_C=\operatorname{Var}_{\rho_0}G(0)+\int\sum_k\operatorname{tr}(\rho_t Z_k^\dagger Z_k)\,dt$. Since $Z_-=-r Z_+^\dagger$, the response coefficient on $\operatorname{Re}(\overline{(L_+)_{ij}}(Z_+)_{ij})$ is $w_+p_j-w_-r^2p_i$. The variance weight on $|(Z_+)_{ij}|^2$ is $p_j+r^2p_i$. Cauchy–Schwarz gives $R_C^2\le AS V_C$.
3. Let $v=2W\partial_\theta\Psi/(\omega_{\max}\sqrt A)$. Then $\langle v,j\rangle_{\mathbb R}=R/\sqrt A$ and $\|v\|^2=T$. For the norm, compare two trajectory expansions with real channel factors $a_k',b_k'$ multiplying each jump. The partial overlap matrix $X$ starts at $\rho_0$. Matching jumps give the gain $a_k'b_k' L_k X L_k^\dagger$ and the two no-jump losses have coefficients $-(a_k')^2/2,-(b_k')^2/2$. Taking the trace cancels the Hamiltonian and gives $\partial_t\operatorname{tr}X=-\tfrac12\sum_k(a_k'-b_k')^2\operatorname{tr}(L_k^\dagger L_k X)$. At parameter separation $\epsilon$ the real terminal overlap therefore drops by $\epsilon^2\omega_{\max}^2 AT/8+o(\epsilon^2)$. This is half the squared vector distance to leading order. Termwise differentiation is valid by the factorial bound on the finite-time ordered jump integrals.

**Interpolation.** With $P$ the orthogonal projection on the signed reference span, step 2 applied to every linear combination gives $\|Pv\|^2\le S$. Let $e=j/\sqrt V$. Then $\|(1-P)e\|\le\eta$. Weighted Cauchy–Schwarz on the two perpendicular parts gives, for $\xi\ge0$,
$$
 |\langle v,e\rangle_{\mathbb R}|^2
 \le (\|Pv\|^2+\|(1-P)v\|^2/(1+\xi))
      (\|Pe\|^2+(1+\xi)\|(1-P)e\|^2)
 \le \frac{(T+\xi S)(1+\xi\eta^2)}{1+\xi}.
$$
The infimum is $F_\eta$. Indeed after setting $y=1+\xi$ the varying terms are $S\eta^2 y+(T-S)(1-\eta^2)/y$ for $y\ge1$. This also proves monotonicity in both $S$ and $T$ separately.

## From entropy and activity alone, given the detector calibration

Write $x=\Sigma/A$ and $z(x)\in[0,1)$ for the nonnegative inverse of $g$. Both $z^2$ and $z$ are increasing and concave. Indeed the inverse of $z^2$ has the convex series $2\sum_{k\ge0}t^{k+1}/(2k+1)$, and the square root preserves concavity here.

**Kinetic.** Take $S=z(x)^2,T=1$ in the bound. These upper values follow by Jensen and $|h|\le1$. Put $m=x/2$ and $z=z(x)$. The exact condition for $R^2/V\le\Sigma/2$ universally at these resources is
$$
 m\ge1\quad\text{or, for }m<1,\qquad
 \eta\le\sqrt{m(1-z^2)}-z\sqrt{1-m}.
$$
Indeed $z^2\le m$. Up to its plateau the square root of the ceiling is the cosine of $\arccos z-\arcsin\eta$. For $m$ small the allowance is $m^{3/2}/6+O(m^{5/2})$. At $m=0$ the precision ceiling is $A\eta^2$. Thus even a tiny fixed positive residual allowance prevents a universal bound by any fixed multiple of entropy alone.

**Affinity and the full gradient.** With $h=0$ the choice $|d|=1$ gives $S=T=1$ at any entropy. The unrestricted physical log-rate gradient with squared $\ell^1$ norm divided by $V$ also has ceiling $A$. Its norm takes a supremum over the slope cube, which contains this direction. Tying the two slopes in each pair instead gives the kinetic result.

**Mixed.** Suppose only $|d|\le D\le1$ is known. The exact universal ceiling for $R^2/(AV)$ is the maximum of $F_\eta(S,T)$ over
$$
 0\le\lambda\le1,\quad x_0,x_1\ge0,\quad
 (1-\lambda)x_0+\lambda x_1=x,\qquad u_i=z(x_i),
$$
$$
 S=(1-\lambda)u_0^2+\lambda[D+(1-D)u_1]^2,\qquad
 T=1-2\lambda D(1-D)(1-u_1).
$$
For a fixed displacement bias $u$, absolute values and increasing $|h|$ to $1-|d|$ can only increase both terms. Now $(|d|+(1-|d|)|u|)^2$ and $1-2|d|(1-|d|)(1-|u|)$ are convex in $|d|$. Splitting a slot between $0$ and $D$ with the same average $|d|$ increases both weakly. Apply Jensen to $z$ and $z^2$ separately in each population. This gives the formula, including $D=0$ by direct substitution. For compactness optimize over the two allocated entropy shares with sum $x$, using zero contribution at zero mass. The bounded terms times mass extend continuously there. Any entropy allocated to a missing population can be given to a present population without decreasing either term.

If the traffic fractions and slope magnitudes $(|h_i|,|d_i|)$ are specified, skip the splitting. Maximize the same $F_\eta$ with the corresponding weighted averages of $(|d_i|+|h_i|u_i)^2$ and $h_i^2+d_i^2+2|h_i d_i|u_i$ over the entropy allocation. Actual known slot values may of course give a tighter bound.

## Sharpness, including a detector that starts blank

We give one construction for both claims. It uses the resolved parallel pairs of [Titov's counter][titov] with an extra fair label that reverses the rate slopes. The label makes the signed projection exact even in a mixture of active and quiet preparations.

Use $\omega_{\max}=1$ and omit zero-mass groups. Choose any optimizing split with traffic fractions $a_i$ and nonnegative slopes $(h_i,d_i)$. Use two active sites $0,1$ and, optionally, one isolated site. Prepare the active block with probability $p\in(0,1]$, uniform inside it. Put $c=A/(p\tau)$. Use zero Hamiltonian and ordinary rank-one jumps (square root of rate times destination ket and source bra). For each $i$, $\sigma=\pm1$ and $j=0,1$, use a physical pair
$$
 j\longrightarrow1-j:\quad c a_i(1+u_i)/4,\qquad
 1-j\longrightarrow j:\quad c a_i(1-u_i)/4 .
$$
The log-rate slopes are $\sigma(h_i+d_i)$ and $\sigma(h_i-d_i)$ respectively. Two different physical pairs can therefore connect the same sites. Keep the labels resolved. These are adjoint pairs and the uniform active mixture stays stationary. Conditional on activity, the count $K$ is Poisson with mean $A/p$. At each arrival the group has law $a_i$, the label $\sigma$ is fair, and the orientation $\epsilon=\pm1$ has conditional mean $u_i$ independently of $\sigma$. The site always flips. The physical mean traffic is $A$, and entropy production is $A\sum a_i g(u_i)$ exactly.

The escape rate has zero first derivative by the fair splitting. The log likelihood derivative of the resolved record, including the empty record, is
$$
 U=\sum_{\rm arrivals}\sigma(h_i+d_i\epsilon)=P_0+Q,\qquad
 P_0=\sum\sigma(d_i+h_i u_i)\epsilon,\qquad Q=\sum\sigma h_i(1-u_i\epsilon).
$$
Its components have variances $AS$ and $A(T-S)$. $P_0$ is a deterministic signed integral. **$Q$ is perpendicular to every such integral**, even with times and individual source pairs resolved. Condition on the count and times. Different arrivals give zero cross terms by the fair label in $Q$ and the deterministic flip. At the same arrival the uniform starting site makes the physical pair index $j$ uniform independently of orientation. Each signed gain then gives zero by $\mathbb E[(1-u_i\epsilon)\epsilon\mid i]=0$. The proof still works upon dropping the first summand of $Q$.

For a linear detector with independent gains on both orientations, take $p=1$. Combine the unit versions of $P_0,Q$ with coefficients $\sqrt{1-t^2},t$ where, for $T>0$, $t=\min(\eta,\sqrt{1-S/T})$. The response is covariance with $U$, so this gives equality. All gains are fixed at their nominal values. If $S=0$ use $\sum\sigma\epsilon/\sqrt A$ for the unit signed part. If $T=S>0$ use just the signed part. Zero tangent gives zero response.

**Predictable antisymmetric gains.** Keep all of $P_0$ and omit only the first increment of $Q$, writing the result as $Q'$. Start blank. The first mark reveals the next site. At a known source $j$, any desired gains $b_+,b_-$ for the two outgoing orientations within $(i,\sigma)$ are feasible. Before the arrival assign plus gains $b_+$ to pair $j$ and $-b_-$ to pair $1-j$, with each minus gain the negative of its paired plus gain. Flip the known site on every arrival. This needs three controller states.

Write $\kappa=1-p(1-e^{-A/p})/A$. The variance of $Q'$ and its covariance with $Q$ both equal $\kappa A(T-S)$, since one term is lost exactly on nonempty records. Replace $Q$ by the unit version of $Q'$ in the mixture of unit vectors above. Its residual fraction is exactly $t$. The precision divided by $A$ is
$$
 \left(\sqrt{(1-t^2)S}+t\sqrt{\kappa(T-S)}\right)^2.
$$
As $p$ decreases to zero this tends to $F_\eta(S,T)$ at unchanged $A,\Sigma,\eta$. This establishes a supremum with finite rates at each step. The construction allows a stationary reducible model, resolved parallel pairs and perturbation signs of either kind across pairs. It gives no claim of sharpness with a specified homodyne phase, a fixed upper rate, a uniform mixing time or a requirement that every kinetic slope equal $+1$.

## Checks and use in OPH

Run `python3 -IBS check.py` here for exact checks of the marked records, projection and counter, plus numerical checks of the threshold and optimization inequalities. The proof above gives the continuum statement. No external review or award is implied.

On the reference law [N and the three leaves](../switch/PAIRING.md) test a related variance comparison directly. The nominal and varied weights there describe supplied donor commands. Applying the quantum bound to that law still requires the physical channel pairing, entropy budget, rate perturbation and measured time interval for the same experiment. A number of receipts alone does not establish any of them.

[problem]: https://openrsi.foundation/openrsi-physics/commons/p/PC-000416/
[kwon]: https://arxiv.org/abs/2411.18108
[vu]: https://arxiv.org/abs/2411.19546
[76]: https://github.com/OpenRSI-Foundation/physics-commons/issues/76
[210]: https://github.com/OpenRSI-Foundation/physics-commons/issues/210
[1110]: https://github.com/OpenRSI-Foundation/physics-commons/issues/1110
[5732]: https://github.com/OpenRSI-Foundation/physics-commons/issues/5732
[titov]: https://github.com/DTitovAI/physics-commons-research/blob/073170e8db0f49cea9b8fe6daabf9ae060c674c8/pc-416-mixed-response/proof.md
