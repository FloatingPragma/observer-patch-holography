# Two separated middle devices and one receiver bin

[PC-012616](https://openrsi.foundation/openrsi-physics/commons/p/PC-012616/) · [Inclusive derivation](JOINT.md) · [Replay of the bounds](bounds.py)

This calculation concerns a supplied relativistic field and apparatus. The separate [OPH comparison](README.md) uses only paid receipts. There is no identification of their units.

## Preparation and choice

Use a real free Klein–Gordon field in $1+1$ Minkowski dimensions with $m=1/20$ and signature $(+,-)$. Use real nonnegative smooth unit-integral profiles in boxes of sup radius $r=1/32$ about the indicated points in $(t,x)$.

| Profile | Centre | Operation |
|---|---|---|
| $f$ | $(0,0)$ | Sender chooses the sign $s=\pm1$ of a source. |
| $g$ | $(1,0)$ | A reads a Ramsey qubit. |
| $h$ | $(2,0)$ | A drives the field according to its own record. |
| $k$ | $(2,8)$ | B drives the field. |
| $w$ | $(5,6)$ | Receiver weights its reported positions in a bounded bin. |

We report weighted densities with $\int w=1$. For a physical acceptance probability use $w/\|w\|_\infty$ and divide each bound by the same positive norm.

A is in the future of the sender and spacelike to the receiver. B is in the past of the receiver and spacelike to the sender. A and B remain spacelike throughout. They draw one common fair sign $l$ before the experiment. Neither receives information about the other device during the operations.

Write $F,G,H,K$ for retarded convolutions of $f,g,h,k$. Our source convention $T\exp(i\int j\phi)$ gives a positive retarded shift. In the cone the Green function is

$$
G_R(t,x)=\tfrac12\,{\bf1}_{t\ge |x|}J_0(m\sqrt{t^2-x^2}).
$$

Indeed in null coordinates $u=t-x,v=t+x$ the operator is $4\partial_u\partial_v+m^2$. The series $\sum_{n\ge0}(-m^2uv/4)^n/(n!)^2$ solves the interior equation and equals one on each edge, giving the delta source with the displayed prefactor. We use $|J_0(z)|\le1$ from the angular average of $\cos(z\sin θ)$ and $J_0(z)\ge1-z^2/4$ from the same average.

Take the field vacuum and a sender control in a $Z$ eigenstate of eigenvalue $s$. Coupling through $Z f$ gives the signed drive. Read the control in any basis and sum both outcomes. Equivalently fix its initial eigenstate and switch the sign of the coupling. A more general unobserved sender coin with a biased mixture of the two signs multiplies each sign-odd term by its mean.

A starts a qubit in $+X$, couples through $Zg/2$, then copies its $-Y$ result to an initially blank binary memory before the $h$ pulse. Denote the memory observable pulled back to the initial space by $R_s$. Its square is one. The relative phase of the two qubit amplitudes is the negative of the smeared field, so in the vacuum

$$
\langle R_s\rangle=s\mu,\qquad
\mu=\exp[-\operatorname{Var}_0\phi(g)/2]\sin\!\int g F>0 .
$$

This follows by taking the Gaussian characteristic function of the smeared free field. The phase lies between $1/4$ and $1/2$ by the strict timelike separation and the Green function bounds. The memory can be read or copied locally into an environment. Keep it until it controls the pulse $l a h R_s$ at A. B emits $lbk$, with real gains $a,b$. Trace all outputs. No detector result is selected.

## Exact inclusive two-point difference

Use the interaction picture at **each insertion time** from the [joint derivation](JOINT.md). During each linear pulse its control commutes with the instantaneous free field and is conserved through the pulse. Conjugate the resulting shift back through the preceding operations. The result on the sender eigenstate sector is

$$
\Phi_s(y)=\phi(y)+sF(y)+Z G(y)/2+l[aR_s H(y)+b K(y)] .
$$

Here $Z$ belongs to A. A later source has zero retarded contribution at earlier insertions. The memory need not commute with earlier fields. Averaging over $l$ kills every term linear in $l$ before using any factorization. Since $\langle Z\rangle=0$, the inclusive two-point function relative to the same free vacuum is

$$
G_s-G_{\rm vac}=F\otimes F+G\otimes G/4+a^2H\otimes H+b^2K\otimes K
+s\mu ab(H\otimes K+K\otimes H).
$$

In particular this increment is positive semidefinite on the indicated family. The last block is the sum of $(aH+s\mu bK)^{\otimes2}$ and $(1-\mu^2)b^2 K^{\otimes2}$. For the real symmetric pairing $Q$ of any Hermitian receiver kernel the sign contrast is exactly

$$
C_+-C_-=4\mu ab\,Q(H,K).
$$

Turning off either lobe or replacing the common sign by independent fair signs removes the contrast. If the sender is absent, $F$ and the Ramsey mean disappear, so the difference from absence includes $Q(F,F)$. Comparing opposite signs isolates the effect requiring both lobes. With a variable sender strength $c$, the odd term uses $\sin(c\int gF)$ and already occurs to first order in $c$ and first order in each emission. The receiver calculation is leading order in its own coupling throughout.

## A sampled positive reading

Keep both sampling factors of [Anastopoulos, Hu and Savvidou, Eqs. 6–16](https://arxiv.org/pdf/2208.03696#page=11). In the detector rest frame use $A_x(y)=(2πσ^2)^{-1}\exp(-|y-x|_E^2/(2σ^2))$ with $0<σ\le1$. We normalize the amplitude to unit integral. For the paper's peak-one Gaussian divided in probability by the volume $πσ^2$, multiply the following $Q_σ$ by $4πσ^2$. The geometry of the reported bin remains fixed.

Use $R(d)=\int e^{-iq\cdot d}\,dν(q)$ with any smooth nonnegative unit density supported in $0.052\le q^0\le0.054,\ |q^1|\le0.005$. This is a forward timelike threshold spectrum. In the convention of [Koliopoulou, Anastopoulos and Savvidou, Eqs. 1–4](https://arxiv.org/pdf/2602.14175#page=4) one implementation has a blank vector of zero momentum, excited space $L^2(ν)$, translation generators multiplying by $q$, stable excited projection and Hermitian transition between the blank and the constant unit vector. Its mean current is zero. This specifies the spectral kernel. It does not assume a spacelike commutation rule for a single extended probe.

A local current can realize the same shape in the [momentum channel of Eq. 4](https://arxiv.org/pdf/2602.14175#page=5). Use a second free scalar $\chi$ of mass $M=1/50$ with vacuum and smeared Wick square $J=:\!\chi^2\!:$ as detector current. The current creates two particles. Its spectral measure is proportional to the convolution of two future mass shells. At total rest energy $E$ the integral reduces to $\int dp\,\delta(E-2\sqrt{p^2+M^2})/(p^2+M^2)$ up to constants. It has density proportional to $1/(E\sqrt{E^2-4M^2})$ for $E>2M$. By invariance take $E=\sqrt{q^2}$ throughout the chosen box. Divide the target density by this strictly positive smooth density there and scale by a common positive constant to get a bounded momentum effect between zero and one. It commutes with translations. The current is local by free-field commutativity. We write the negative Fourier sign of the cited detector kernel. With the usual positive-energy matrix element $\langle q|J(y)|0\rangle\propto e^{+iq\cdot y}$ in signature $(+,-)$, conjugate the kernel and $T_x$ throughout. Use the corresponding free vacuum background in each convention. Every subtracted pairing of real profiles here is unchanged. The final momentum selection can be global. A macroscopic recording model still needs justification.

$$
T_x U(q)=\int A_x(y)e^{-iq\cdot y}U(y)\,dy,\quad
Q_σ(U,V)=\Re\int w(x)\overline{T_x U(q)}T_x V(q)\,dx\,dν(q).
$$

This is a Gram form. With the free background removed all receiver bins are nonnegative on the stated preparations. Over a finite window the integrated coefficient is finite, so sufficiently small coupling permits the complementary no-click probability at this order. The raw response before subtraction has the transition-amplitude interpretation. Positivity of the subtracted marginal on these inputs does not establish a positive operator on arbitrary input states.

**Explicit contrast at finite bandwidth.** Uniformly over the displayed profiles,

$$
10^{-6}e^{-5/σ^2}<Q_σ(H,K)
\le \tfrac14\exp[-(3-4r)^2/(4σ^2)] .
$$

For the upper bound, $H(y)$ requires $(y^0-x^0)-(y^1-x^1)\ge3-4r$. The displacement under $A_x$ is Gaussian with independent components of variance $σ^2$. Apply the one-sided exponential moment bound and $|H|,|K|\le1/2$.

For the lower bound write $y=x+u,z=x+v$. In the box $|u|_\infty,|v|_\infty\le8$, the phase magnitude is at most $16(0.054+0.005)<1$. Retarded ages for the two emissions are at most $11+2r$, so all Green functions in the cones are positive there. Use just the square of radius $1/8$ around $(2,-2)$ for $u$ and the square of radius $1/8$ around zero for $v$. Each endpoint is inside the future cone of every point of its corresponding source and $H(y),K(z)\ge1/4$. The cosine is at least $1/2$. The combined Gaussian exponent in absolute value is at most $[(17/8)^2+(1/8)^2]/σ^2<5/σ^2$. The square areas are each $1/16$. The four coordinate tails outside the large box can cost at most $2e^{-32/σ^2}$. Thus after factoring out $e^{-5/σ^2}$ the remaining lower bound exceeds $1/(32\cdot256\cdot49)-2/2^{27}>10^{-6}$.

This is a change in the weight assigned to a **reported position**. The Gaussian samples points in the causal future of A. Cutting both arguments to a neighborhood of the recorded bin disjoint from that future gives zero. The estimate does not show that a receiver confined to the bin can access the change there. The limit of small $σ$ is a mathematical control. Physical decoherence may forbid such a resolution.

## A criterion for arbitrary compact calibration pulses

The dependence can also be tested without estimating oscillatory tails. Allow the two emission profiles to have either sign. Replace $h,k$ by $(\Box+m^2)u,(\Box+m^2)v$ with arbitrary real smooth compact $u,v$ in the respective open lobe boxes. The retarded shifts are exactly $u,v$ and both free displacements vanish at completion. The earlier Ramsey calculation stays unchanged.

For a fixed receiver and $ab\ne0$, independence for **all** these choices holds exactly when the real symmetric part of its kernel vanishes on the product of the two lobe boxes. This follows from the contrast formula by testing localized products. For Gaussian sampling the factor $\int w(x)A_x(y)A_x(z)\,dx$ is strictly positive everywhere. For any nonzero finite nonnegative compactly supported spectrum, $\Re R(z-y)$ is real analytic and positive at zero. It cannot vanish throughout the open set of lobe differences. Choose two sufficiently small bumps around a nonzero pairing to get a nonzero contrast of fixed sign. This includes arbitrarily broad compact spectra inside the forward timelike cone, with no uniform lower bound claimed. The result tests the sampled formula even when a free outgoing field alone would miss both pulses.

### Even conditioning on a click can distinguish the settings

There is a two-channel test for the compact pulses that needs no Gaussian tail estimate. Choose nonnegative, nonzero $u,v$ in the original lobe boxes. Use the preceding small spectral box as channel 1 and a second smooth nonzero channel in $0.49\le q^0\le0.51,\ 0.39\le q^1\le0.40$. Both channels are forward timelike. They can be disjoint momentum selections in the same detector. Rescale their efficiencies together if necessary.

For any two sampled points in the respective pulse supports, $|d^0|\le1/16$ and $|d^1-8|\le1/16$. The phase magnitude in channel 1 is less than one. In channel 2 it lies between 3 and 3.3. Hence the cosines have strictly opposite signs, uniformly in the reported position. Both channels have positive weights for either sender sign since $0<\mu<1$ and the individual pulse transforms have positive squared norms. For $a,b>0$ the first weight increases and the second decreases as the sender switches from minus to plus. This excludes proportionality. Even the probability of channel 1 **given** a click in the two channels inside the bin increases. Conditioning on a sender or middle outcome is never used. If both insertions were confined to the recorded bin, both compact pulses would be invisible. In fact the unsmeared midpoint of the two compact pulses also misses the bin.

**A positive table if the middle memory is retained for audit.** One explicit convention allocates half the free receiver background to each value $r'=\pm1$ of the memory, after averaging the common sign. To see that the subtraction can be made on the joint table, resolve the raw amplitude with the final memory projector pulled back through the background evolution, $P_{r',s}=(1+r'R_s)/2$. Its weight in the initial preparation is $(1+r's\mu)/2>0$. After the sign average, the contribution of the two compact pulses in each sector is exactly this weight times

$$
\int |a r' T_x u(q)+b T_x v(q)|^2\,dν_i(q),
$$

with $ν_i$ the channel measure. All other raw terms together are a squared norm independent of $a,b$. Indeed the controlled sources commute with the stored record and the terms linear in the common sign cancel even after this projection. Each $\|T_x u\|_{ν_i}$ has a strictly positive minimum on the closed bin. The phase variation across a single pulse is less than one in both channels, and the Gaussian amplitude is continuous and strictly positive. The corresponding $v$ norm and the smeared free vacuum response are bounded there. Fix $b>0$ and take $a$ sufficiently large and finite. By the reverse triangle inequality all four sectors then exceed their assigned backgrounds at both settings. With gains fixed, choose the receiver coupling small enough for the residual no-click weights to be positive in each sector, whose zeroth-order mass is strictly positive. A sender readout in the $X$ basis merely splits these entries in half. This convention is a positive finite preparation test with the required inclusive marginal. It supplies neither a unique joint subtraction prescription nor positivity on every quantum input.

## A failed probability test after removing the sampling

For comparison use the unsmeared midpoint expression of [Eq. 17](https://arxiv.org/pdf/2208.03696#page=13) with the original nonnegative $h,k$ and the explicit small spectral box,

$$
Q_0(U,V)=\int w(x)\Re R(d)\,U(x-d/2)V(x+d/2)\,dx\,dd .
$$

The subscript denotes a separate replacement of the kernel. The normalized Gaussian amplitudes have a different small-width limit. The paper conditions the replacement on scale separation and positivity. We test extending it to these drives.

The union of the future cones of the $h$ box is convex and misses the receiver bin. Thus $Q_0(H,H)=0$. Each endpoint contributing to the mixed term has time at least $2-r$, hence at most $8+3r$. The possible differences satisfy $|d^0|\le7, |d^1|\le22$ by finite propagation speed. These same bounds work for the $K,K$ term. Throughout these ranges the phase magnitude is less than one and the propagators in the cones are nonnegative. On the square of radius $1/16$ around $d=(0,8)$ the endpoints are near $(5,2)$ and $(5,10)$, with $H,K\ge1/4$. Consequently

$$
Q_0(H,K)\ge1/2048,\qquad 0\le Q_0(K,K)\le 14\cdot44/4=154.
$$

On a separate vacuum control with just the two classical sources $h-δ k$, choose $δ=1/(2048\cdot154)$. The same free subtraction gives

$$
Q_0(H-δK,H-δK)\le-1/(2048^2\cdot154)<0.
$$

The formal midpoint contrast therefore fails a probability check. The sampled calculation and the compact causal control remain distinct. None of the three calculations establishes the size of errors from decoherence, vacuum calibration or subsequent approximations on an actual macroscopic apparatus.
