# Which of the two actuator roots can carry the detector memory?

**2a · Observer measurements.** Consider the ordinary pentagon preparation, with two signed unit vectors $u,v$ and the twelve-direction readout of [Return Vote](../return_vote/QUANTUM.md). Ask for one actuator to write the words and to turn a column storing the eight independent variations in this readout. Retain the same action of every proper chart change on the column. Require that every pulse keep the column in this eight-dimensional space. This is a proposed design constraint. Return Vote itself makes no such demand. The final law remains open.

The constraint selects one coefficient in the [two-ring family](../return_vote/instrument.py). It also gives reversible dynamics on the whole represented three-dimensional complex system, including both independent relative phases. The repair uses only real columns. A physical identification of the parameter of this motion is a separate premise.

## The question in the twelve readings

Let $x_i$ be the twelve unit directions in the order used by the vote. For given $u,v$ the two sign comparisons and retries yield
$$
 p_i=\frac{(1+u\cdot x_i)(1+v\cdot x_i)}{4(3+u\cdot v)}.
$$
Write $p_i-1/12=O_i+E_i$ in odd and even parts under the antipodal permutation. The possible differences span the eight-dimensional space $V$ of linear and traceless quadratic functions of the directions. Indeed the unit directions have isotropic second and fourth moments and zero odd moments through degree three. The linear part has dimension three, and the even part is the whole five-dimensional space of centered antipodally even words. Taking $u=v$ and then both negatives isolates these parts by subtraction and addition. No unknown field enters the definition of $V$.

The [cost derived from preserving certain inputs](../return_probe/SELECTION.md) suggests the column
$$
 m_i=4(O_i+\sqrt5 E_i)=b\cdot x_i+\sqrt5(x_i^TQx_i-1/3),
 \qquad b=\frac{u+v}{3+u\cdot v},\qquad Q=\frac{I+(uv^T+vu^T)/2}{3+u\cdot v}.
$$
The coefficient test below needs only the space $V$. This relative weight is needed to identify the motion with a reversible turn on the represented preparations. Other linear encodings inside the same space cannot fix a failure of invariance.

## The root is fixed in this family

Use $D_i(h)=A_{0i}+hA_{1i}$ with the original near ring and last slot. Only the coefficient of the outer two-step difference can change. By the [bracket witness](../return_vote/test_boundary.py) closure requires $h^2-h-1=0$. Both roots suffice since the integer coefficient identity for closure holds at $\phi$ and hence under its algebraic conjugation. This argument also transfers injectivity and the one-dimensional centre by the nonzero minors. All invariant spaces below have zero sum and use zero in the thirteenth slot.

Let $w_i$ be the unnormalized vertex with coordinates in $\mathbb Z[\phi]$. Replace $\phi$ by $1-\phi$ there to get $w'_i$. The three columns of $w'$ are perpendicular to $V$. They are odd and their products with the linear columns sum to zero by $\phi(1-\phi)=-1$. They span the complement in the zero-sum subspace. The real coefficient vectors
$$
 f=e_1+e_{\bar1}-e_0-e_{\bar0}, \qquad
 L(h)=\sum_j w'_j(D_0(h)f)_j
$$
supply a simple test. Here $\bar j$ denotes the antipode. The column $f$ is in $V$. The [exact check](exact.py) multiplies the same integer arrays as the service. It verifies that $L$ is affine with nonzero slope and has root $1-\phi$. Thus the positive root leaks a visible contrast outside the chosen memory, even infinitesimally. This excludes the positive root for this service alone. It leaves encodings with additional memory or a different chart action open.

At $h=1-\phi$ the proper turns are still internal. For the fivefold shift $S$ in the [calibration](../return_vote/CALIBRATION.md), the opposed generator is $S^T-S+h((S^2)^T-S^2)$. On modes where $S$ has eigenvalue $e^{-ik\theta}$ for $\theta=2\pi/5$ and $k=1,2$ its eigenvalues are $2ik\sin(\pi/5)$. The opposite modes are conjugates. The constant and polar components stand still. Holding for $-\theta/(2\sin(\pi/5))$ produces $S$. These shifts generate all 60 chart changes.

## The eight components close

For a real three-vector $x$ write $C_x y=x\times y$ and $s=\sin(\pi/5)$. On the complex vector space of dimension three set
$$
 T_i=i C_{x_i}-\sqrt5(x_i x_i^T-I/3),\quad
 F_i=(I-x_i x_i^T+i C_{x_i})/8,\quad
 W(X)_i=\operatorname{tr}(T_i X).
$$
Here $i$ multiplying a matrix denotes the imaginary unit. Each $F_i$ is one quarter of a rank-one projector and the twelve sum to the identity. The real symmetric and imaginary antisymmetric parts of the $T_i$ span the eight traceless Hermitian directions by the same moment identities. Thus $W$ is a linear isomorphism from traceless Hermitian matrices onto $V$.

The essential identity at the negative root is
$$
 \sum_k D_i(1-\phi)_{kj} T_k=-i s[T_i,T_j].
$$
The [finite proof](exact.py) verifies all 144 identities in $\mathbb Q(\sqrt5)$ with no numerical matrix exponentials. To see the arithmetic behind it, put $\ell^2=\phi+2$, $A_i=-3\sqrt5(x_ix_i^T-I/3)$ and $B_i=C_{w_i}$. Then $T_i=A_i/3+iB_i/\ell$. Multiply the real identity by six and the imaginary identity by $18\ell$. The coefficients used in the code follow from $2s/\ell=\phi-1$ and $2s\ell=\sqrt5$.

By skew symmetry the identity gives $D_i W(X)=W(-i s[T_i,X])$. Exponentiation now proves for any real command $a$, with $H=s\sum_i a_i T_i$,
$$
 e^{tD(a)} W(X)=W(e^{-itH} X e^{itH}).
$$
This proves invariance and supplies the continuous reversible group on this block for any fixed command. The columns span all traceless generators. The result uses the exact family, including intermediate strengths, as an architecture choice. A finite list of rounded records alone does not force that family.

## Why the real memory can be read after every turn

For two initial filters put $\rho=I-2Q+i C_b$. Its trace is one. Take the axes along $u+v$, $u-v$ and their perpendicular, treating the parallel limits by continuity. The first diagonal entry vanishes. The other two are nonnegative, sum to one and have product $|b|^2$. Thus $\rho$ is a rank-one projector. Direct substitution gives $\operatorname{tr}(F_i\rho)=p_i$ and $W(\rho-I/3)=2m$. No matrix from this argument is inserted into the [repair](drive.py).

For the reverse direction, write a unit complex ray as $a+i d$ with $a,d$ real perpendicular, after a choice of phase. The real part of its projector has eigenvalues $\alpha,1-\alpha,0$ for $\alpha\ge1/2$. Its imaginary term is $i C_b$ where $b=a\times d$. Then $Q=(I-\operatorname{Re}\rho)/2$ has eigenvalues $1/2,M,1/2-M$ where $M=\alpha/2=(1+\sqrt{1-4|b|^2})/4$. The real inverse used in the circuit is
$$
 b=\sum_i m_i x_i/4,\qquad
 Q=I/3+\sqrt5\sum_i m_i x_ix_i^T/8,\qquad
 z=b/M,\quad yy^T=zz^T+4I-4Q/M.
$$
The first two formulas use the port moments. In the indicated eigenbasis the last matrix has only one possible nonzero eigenvalue, $4-|z|^2$ in the $1/2-M$ direction. This also covers $b=0$ and $y=0$. Then $(z+y)/2,(z-y)/2$ are unit polarizers giving exactly $b,Q$. Changing the sign of $y$ just swaps them. This proves that every transported pure column admits the same sign reader. A mixture of preparations evolves by averaging the unnormalized event weights.

## 2b · From a pulse to an interval

For a positive single-port drive the three eigenvalues of $H$ in decreasing order are
$$
 s(1+\sqrt5/3),\qquad s(-1+\sqrt5/3),\qquad -2s\sqrt5/3 .
$$
The adjacent gaps are $2s$ and $(\sqrt5-1)s$. Their ratio is $\phi$. They come from the actuator bracket and its angular action, independently of the [population spectrum](../return_vote/corner_spectrum/DERIVATION.md). They satisfy the irrationality premise of the [two-frequency theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63).

A pure input supported on all three eigenvectors and the twelve probabilities at a later appointment suffice in the ideal limit. The probabilities determine the output. If a mixture of pulse durations produces the same pure output as one fixed duration, all constituents coincide almost surely by positivity. Both relative phases therefore agree almost surely and that theorem fixes the common pulse duration. The hypothesis on the input matters. A pole eigenray would teach nothing about elapsed exposure.

Finite counts, a possibly unknown number of laps, periods of inactivity and possible changes to the driven port all weaken this implication. A return in the [experiment](PLAN.md) is a contact event, and its exposure is set by the apparatus. It establishes no relation to a freely running clock, gravitational redshift, distance or mass.
