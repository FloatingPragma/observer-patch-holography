# One fixed measurement at every relay

**[PC-011630](https://openrsi.foundation/openrsi-physics/commons/p/PC-011630/) · Proposed solution · 2a and 2b.** For every chain of $m\ge2$ independent noisy Bell pairs, a single six-outcome measurement, identical at all relays, certifies an entangled measurement at **every** relay at visibility $v\ge 19/20$ per link. Only the two ends have external inputs. The tolerance of at least 5% white noise per source is uniform in length. The witness uses overlapping windows from one experiment. It makes no claim of entanglement swapped from end to end.

The question comes from [Tavakoli et al.](https://arxiv.org/abs/2104.10700). We use the correlations of [Branciard et al.](https://arxiv.org/abs/1112.4502) and the sharp separable bound of [Feng-Yuan Kuang, PCR-6445](https://openrsi.foundation/openrsi-physics/commons/r/PCR-6445/). [Kuang's protocol](https://github.com/fykuang02/PC-11630/tree/v1) changes the settings at internal stations to take turns as wings and centres. Here one permanent **extremal** measurement does all three jobs, including providing the settings for other stations through its recorded outcomes. The exterior comparison uses the path reduction of [Fritz, Theorem 2.9](https://arxiv.org/abs/1206.5115).

## The comparison

Number the laboratories $0,\ldots,m$. Each records one of four pairs of signs $(b_0,b_1)$ or one of two flags $f_0,f_1$ on its own trial record. Score **both** signs as zero on either flag. The end laboratories have independent, freely chosen binary inputs. All source systems are independent before measurement. Only local operations are allowed until the records are compared. No common randomness is available to the instruments. Match trials independently of outcomes. No synchronization of elapsed times enters the test.

For each $1\le j<m$ read the triple $j-1,j,j+1$. For each $x,z\in\{0,1\}$ form a cell as follows.

| Side | If the wing is an endpoint | Otherwise |
|---|---|---|
| Left | Use endpoint input $x$ | Fix left endpoint input 0 and require outcome $f_x$ at $j-2$ |
| Right | Use endpoint input $z$ | Fix right endpoint input 0 and require outcome $f_z$ at $j+2$ |

Keep **every** result of the three tested laboratories. The left wing contributes its $b_x$, the right wing its $b_z$. Let $E^k_{xz}$ be the mean of their product times the centre's $b_k$ in the cell. For each centre form

$$
 I_j=\tfrac14\sum_{xz} E^0_{xz},\qquad
 J_j=\tfrac14\sum_{xz}(-1)^{x+z}E^1_{xz},\qquad
 F_j=|I_j|^{2/3}+|J_j|^{2/3}.
$$

Set $F_j=0$ if any required cell has zero probability. The network inequality is

$$
 \boxed{\min_{1\le j<m} F_j\le1.}
$$

It holds for every network-local model and for quantum models with even one separable relay measurement. Here separability means that every effect at that station is separable across its two inputs. All the frequencies come from the same four endpoint input pairs. Conditioning is division by observed cell probabilities. One can clear the denominators by multiplying each local inequality by the two-thirds power of the product of its four cell probabilities and cross multiplying inside the powers.

### Why the outside labels are legitimate

Set aside the two links incident on $j$. The event left of the triple acts only on the remaining left sources and the left endpoint input. After marginalizing unobserved outcomes it prepares a normalized local ancillary system on the outer leg of the left wing, possibly depending on $x$. The right event does the same independently. Neither can select on either central link. Tracing the fixed wing measurement against this ancilla and using the indicated sign gives a binary observable $A_x$ on the left central link, and likewise $C_z$ on the right. Zero scores are equivalent for these means to a fair local sign. A wing at an endpoint already has a free input. The central measurement and the two independent link states are identical in all four cells. The argument applies also to arbitrary classical source variables by conditioning the external variables on their own side. Conditioning on a flag at a wing or at the centre would invalidate this reasoning.

### A short proof of the separable bound

We include a proof of [Kuang's tradeoff](https://github.com/fykuang02/PC-11630/blob/v1/README.md) using second moments directly. Refine a separable centre into positive product terms indexed by $h$. Each leaves the two inner wing systems in a product of normalized states with probability $p_h$. This follows by separate partial traces on the two links. After summing over $h$ the two-wing state is the product of the original marginals. Absorb any random reporting into $h$ and bound each central sign in absolute value by one.

Dilate each wing contraction $A_x$ on the same doubled space to a reflection with diagonal blocks $A_x,-A_x$ and off-diagonal blocks $\sqrt{1-A_x^2}$, embedding the state in the first summand. For these reflections $A_\pm=(A_0\pm A_1)/2$ anticommute and $A_+^2+A_-^2=1$. Write

$$
 a_h=\langle A_+^2\rangle_h,\qquad
 r_+=\langle A_+\rangle_h/\sqrt{a_h},\qquad
 r_-=\langle A_-\rangle_h/\sqrt{1-a_h},
$$

with zero at a vanishing denominator. Then $r_+^2+r_-^2\le1$. Indeed the variance of every real linear combination of $A_\pm$ is nonnegative and the mixed second moment cancels. Define $b_h,s_\pm$ on the right in the same way. Thus $P=|r_+s_+|$ and $Q=|r_-s_-|$ satisfy $P+Q\le1$.

With averages over $h$ and $a=\mathbb E a_h,\ b=\mathbb E b_h$, independence of the unconditional marginals gives $\mathbb E(a_h b_h)=ab$. Consequently

$$
 |I_j|^2\le\left(\mathbb E\sqrt{a_hb_h}\,P\right)^2\le ab\,\mathbb E P,\qquad
 |J_j|^2\le(1-a)(1-b)\,\mathbb E Q .
$$

Taking cube roots and summing gives $F_j\le1$ by three-factor Hölder. This proof works directly for the finite systems of the question. The inequalities pass to separable limits by continuity at positive cell probabilities. A network-local model has the same product refinement given its two central variables and independent local coins. Equivalently take deterministic binary wing answers and use their half-sums and half-differences. Independence matters. A forbidden shared fair bit could choose two constant or two alternating wing functions with the central signs always positive. It would give $I_j=J_j=1/2$ using only classical records.

## One permanent instrument

Let $Z,X$ be Pauli matrices, $P_0=Z,P_1=X$, and $|a_0\rangle=|0\rangle,\ |a_1\rangle=|+\rangle$. Put

$$
 U=\cos(\pi/8)Z+\sin(\pi/8)X,\qquad |h_x\rangle=U|a_x\rangle .
$$

Each source emits $(1-v)I_4/4+v|\psi\rangle\langle\psi|$ with $|\psi\rangle=(I\otimes U)|\Phi^+\rangle$. This local basis choice makes the same real, symmetric link work in either direction. Let $\Pi_b$ be the four joint projectors of $Z\otimes Z$ and $X\otimes X$ with signs $b$. The six effects at every station are

$$
 T_x=\delta|h_x h_x\rangle\langle h_x h_x|,\qquad
 D=(I-T_0-T_1)^{1/2},\qquad
 M_b=D\Pi_bD,\qquad \delta=1/128.
$$

The two $T_x$ report the flags. The largest eigenvalue of their sum is $3\delta/2$ because the overlap of the two product vectors is $1/2$. The six effects sum to identity. At an endpoint put the local state $(I+vP_x)/2$ on its spare input for external choice $x$.

**The measurement is extremal.** Conjugate all effects by $D^{-1}$. The four $M_b$ become Bell projectors. In the Bell basis $(\Phi^+,\Phi^-,\Psi^+,\Psi^-)$ the two flag vectors before this transformation have coordinates $(1/\sqrt2,1/2,\pm1/2,0)$. Their common part and their difference are eigenvectors of $D$, so after transformation they have coordinates $(a,b,\pm c,0)$ with $abc\ne0$. Their first-second and first-third off-diagonal entries force both coefficients to vanish in any linear dependence with the Bell projectors. Thus the six rank-one effects are independent. In a convex decomposition of the measurement each component effect must have support on the same ray. Independence and normalization force the same coefficients. This property concerns the exhibited apparatus. The witness alone cannot identify it uniquely.

## The noise margin

On observing a flag $f_x$ outside the triple, the facing input of the wing has conditional state $(I+vP_x)/2$. Indeed the effect is a product, and projecting one leg of $|\psi\rangle$ onto $h_x$ gives $a_x/\sqrt2$ on the other, since $U$ is real symmetric and $U^2=I$. White noise gives the same probability of this projection. A flag of either kind has probability $\delta/4$ at an internal station and $\delta(1+v/\sqrt2)/4$ at an exterior endpoint with input zero. Opposite flags are on disjoint sources. Even the smallest double-flag cell therefore has probability at least $1/262144$ given its endpoint settings. This is a sampling cost independent of length for each window.

Keep these conditional inputs fixed. For the calculation only, first replace the three tested measurements by ideal Bell measurements. The reported wing sign $x$ then acts as $vP_x$ on the inner input. The link correlator of $P_x$ with the centre's $P_k$ is $v(-1)^{xk}/\sqrt2$ by conjugation by $U$. Hence $E^k_{xz}=v^4(-1)^{k(x+z)}/2$, and both scores before taking powers equal $v^4/2$. This comparison leaves the outside flags in place.

In the actual instrument each sign operator $B=P_k\otimes P_k$ becomes $DBD$. Its change in operator norm is at most $2\|I-D\|$. Telescoping over the three stations, all contractions, changes either averaged correlation by at most

$$
 6(1-\sqrt{1-3\delta/2})<6\delta .
$$

At $v\ge19/20$ both correlations thus exceed $(19/20)^4/2-6/128=0.360378125>1/\sqrt8$. Every $F_j$ exceeds one. More generally choosing $\delta$ sufficiently small gives a fixed measurement for any prescribed $v>2^{-1/8}$. This sufficient threshold has no optimality claim.

## Replay and calibration

Run `python3 -IB check.py` with NumPy. The [checker](check.py) contracts the full six-outcome tables for all four endpoint choices on chains of two through five links. This includes windows with zero, one and two external labels, including flags at endpoints. At $v=0.95$ all ten windows give $I=0.401334727$, $J=0.401317898$ and $F=1.088165833$. At $v=0.8$ the same apparatus gives $F=0.687883212$. The all-length guarantee uses the analytic bound, checked with rational arithmetic.

For OPH this is a test of **which records may enter a comparison**. The sources, quantum instruments, independent trial selection and absence of communication are hypotheses of this experiment. None follows from local receipt clocks alone. A pair of private instruction books can reproduce some statistics of an entangled effect when read together. A comparison made with such access would need a separate independence and locality proof before it could certify a physical relay here.
