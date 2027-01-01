# Which receiver records survive the sum over the other detectors?

[PC-012616](https://openrsi.foundation/openrsi-physics/commons/p/PC-012616/) · [Results and replay](README.md) · [Two controlled calculations](PULSES.md)

## The receiver marginal

Use the scalar version of [Anastopoulos, Hu and Savvidou, Eqs. 6–16 and 18–27](https://arxiv.org/pdf/2208.03696#page=11). We specify a completion for unobserved outcomes. The formula for coincidences alone does not specify that completion. [Qian's earlier result](https://openrsi.foundation/openrsi-physics/commons/r/PCR-6774/) gives a cancellation test and a [shared pointer example](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/4ae05bfbd8bb390181ddb518559d31ecd36eb33e/problems/PC-012616-result/proof.md). Here the two middle devices share only a random sign prepared in advance. A new test below uses positivity on two controlled pulses.

Fix a sender setting $s$, an initial field and apparatus preparation, and a unitary evolution $U_s$ with the receiver interaction omitted. Include the sender and both middle devices, their memories and any local feedback. Trace out **all** of their outputs including failures and no events. One may also average independent preparation flags. Allow no feedback from the receiver readout to those operations. Work to second order in a weak linear receiver coupling $λ$ with a blank initial pointer and orthogonal click channels. For a transition $r$ into the reported bin, the first-order amplitude with the common final evolution removed is

$$
L_{r,s}=i\int f_r(y)\Phi_s(y)\,dy,\qquad
\Phi_s(y)=U_s(y^0)^\dagger\phi(y)U_s(y^0).
$$

This follows by splitting the evolution at the insertion, then multiplying by the inverse final evolution on the left. Thus, even if a middle operation falls between the two insertion times, the inclusive coefficient is

$$
p_s(D)=λ^2 C_s(D)+o(λ^2),\quad
C_s(D)=\int K_D(y,z)G_s(y,z)\,dy\,dz-B_s(D),
$$

$$
G_s(y,z)=\langle\Phi_s(y)\Phi_s(z)\rangle,\qquad
K_D(y,z)=\sum_{r\in D}\overline{f_r(y)} f_r(z).
$$

Integrate continuous channels. The two insertions occur on opposite branches of the closed time path. $B_s$ is the specified background. A subtraction changes the interpretation of the reading and needs its own positivity check. Below we also test replacing $K_D$ by the simplified midpoint formula, for which this Gram representation can fail.

Here is why the sum matters. With zero blank-to-blank first order amplitude, unitarity gives $N+N^\dagger=-\sum_r L_r^\dagger L_r$ for the second order blank term, summing over all clicks. For a compact qubit kick with alternatives $\cos(gF)$ and $i\sin(gF)$ the inclusive order $g^2$ acting on a later effect $X$ is

$$
\mathcal D_F X=FXF-F^2 X/2-XF^2/2=-[F,[F,X]]/2 .
$$

With two such ordered independent kicks preceding every receiver insertion, the mixed coefficient multiplying $g_1^2 g_2^2 λ^2$ is the expectation of $\mathcal D_{F_1}\mathcal D_{F_2}(\sum_{r\in D}L_r^\dagger L_r)$ before subtraction, with bare receiver amplitudes. This includes all nine products. Keeping only the two clicks would retain just one. For overlapping times use the insertion derivation above.

**Decision rule.** For fixed kernels compare $\int K_D\,\Delta G$ with $\Delta B(D)$ for every reported bin. Equality is necessary and sufficient at this order. The no-event probability is the complement over the observation window. Conditional distributions given a click agree whenever the two positive measures are proportional with a nonzero normalization. This can hide a change in the probability of clicking. A common subtraction cancels in the difference. Subtracting the whole experiment on the vacuum separately at each setting erases any vacuum-input difference by construction. A fixed stochastic binning contracts total variation and can merge opposite changes. If the two approximations have bin errors at most $e_+,e_-$, only a contrast exceeding $e_++e_-$ in absolute value certifies its sign.

**Causal case.** Assume causal propagation for the combined apparatus and field. In particular there is no connection from a sender operation to a receiver insertion outside its causal future, also via either middle device. For a local dilation this follows by commuting away spacelike factors and cancelling later operations with their inverses. For separated middle lobes one can do this at fixed shared classical flag. An operation at one lobe cannot change which operation is applied at the other through that flag. A single noncommuting memory acted on at both spacelike lobes need not obey this condition. Suppose $D$ is bounded, closed and separated by a spacelike margin from the sender. Then $\Delta G=0$ on a neighborhood of $D\times D$ for arbitrary changes of the local sender instrument including absence. Support of **both** receiver arguments there suffices for independence with a fixed background. The following test derives a weaker sufficient support property from observable demands.

## What positivity forces for a compact midpoint

Take a free real scalar of mass $m>0$. Let $K_D$ be a smooth Hermitian Schwartz kernel with midpoint in $D$. Use fixed free-vacuum subtraction. Require a nonnegative leading response on the following calibration experiments with the same kernel. These experiments can extend beyond the reported bin. They are separate tests of the apparatus, with the other probes removed.

1. Allow arbitrary compact smooth real profiles $u,v$ as retarded field shifts, with both signs and real amplitudes.
2. Also allow two strictly timelike ordered profiles controlled coherently by two different Pauli operators on a single qubit. The same qubit can visit both supports in causal order. Each pulse has a single conserved control operator during the pulse. No intervening readout is made.

**Claim.** The first test forces $\Re K_D$ to vanish outside $D\times D$. Adding the second forces $\Im K_D$ to vanish there for timelike pairs. In particular, for any causal experiment as above with a microcausal Heisenberg field and tempered correlators, the inclusive receiver coefficient is independent of the spacelike sender.

**Proof.** A classical source $j_u=(\Box+m^2)u$ produces exactly $u$ by retarded convolution. Its completed free-field evolution is a phase. The free smeared field $\phi(j_u)$ vanishes by the equation of motion and the commutator in the time ordered exponential is central. Both statements still hold with a Pauli multiplier $P$ since $P^2=I$. During that drive the shift is $uP$.

Take $u$ supported in a small convex ball disjoint from $D$. Its entire diagonal pairing with $K_D$ is zero since every midpoint of two points of that ball lies inside the ball. On the vacuum the subtracted coefficient for $u+tv$ is therefore

$$
2t\Re K_D[u,v]+t^2 K_D[v,v],\qquad
K_D[u,v]=\int K_D(y,z)u(y)v(z)\,dy\,dz .
$$

The linear term must vanish for both signs of arbitrarily small $t$. Arbitrary $v$ and a cover of the exterior give the first assertion.

On strictly ordered neighborhoods use $X$ first and $Y$ later, initially in the $+1$ eigenstate of $Z$. The completed first pulse has left the qubit unchanged up to a common phase. The two shifts are $u X$ and $tvY$ in the initial representation for $u$ earlier. Since $\langle XY\rangle=i$ and both means vanish, the increment of $G$ is

$$
u\otimes u+t^2v\otimes v+it(u\otimes v-v\otimes u).
$$

The linear coefficient now tests $-2\Im K_D[u,v]$. Reversing which support lies outside the bin changes the sign convention. Localized tests on these products of neighborhoods prove the second assertion.

Only the antisymmetric part of $\Delta G$ can pair with the imaginary part. This is half the change in the field commutator, supported on causal pairs. Outside $D\times D$ every derivative of the smooth imaginary part vanishes on the null boundary by continuity from the timelike side. A smooth multiplier flat on the support of a distribution annihilates it. Locally this follows by cutting off within distance $ε$ of the support and using Taylor bounds to higher order than the order of the distribution and the cutoff derivatives. Inside a neighborhood of $D\times D$ the difference already vanishes. This proves the claim. Singular kernels would need a separate prescription for the product.

**An experimental limit.** If the quadratic reading is bounded below by $-ε$ on the unit circle of drive amplitudes, its real two by two matrix plus $ε I$ is positive semidefinite. With diagonal readings at most $δ,M$, the absolute cross coefficient in that matrix is at most $\sqrt{(δ+ε)(M+ε)}$. This applies separately to the real and the coherently tested imaginary part. It gives a leakage test for any two specified profiles, without an exact support hypothesis.

**Scope.** For a factor $w((y+z)/2)R(z-y)$ with nonzero smooth compact $w$ and continuous $\Re R(0)>0$, the first test already fails with $D$ the closed convex hull of the support of $w$. Choose a small nonzero separation with positive real response. Along its direction take a nonzero point of $w$ arbitrarily close to its extreme supporting plane. One endpoint lies outside $D$. This contradicts the required support. Retaining a positive Gaussian smearing changes the hypothesis on the midpoint. [The explicit calculation](PULSES.md) separates these cases.

These are sufficient calibration conditions on the leading formula. They do not prove that a nonzero covariant, duration-consistent, vacuum-null effect belongs to a bounded algebra. [Anastopoulos and Savvidou, Theorem 1 and Corollary 2](https://arxiv.org/pdf/2611.02135#page=4) give the obstruction for exact effects. In particular the compact sufficient conditions could leave no nontrivial detector in that class.
