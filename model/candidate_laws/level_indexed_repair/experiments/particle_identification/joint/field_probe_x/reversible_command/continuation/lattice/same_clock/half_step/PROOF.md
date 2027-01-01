# Which descriptions of the two correlations survive?

**2a · Finite implication on the [measured tables](README.md).** Use the same joint reading at every proposed cut, unchanged by time reversal. Each result below specifies its timing assumptions. A receipt number labels N’s own record.

## At the enrolled cuts

Write $T$ for the new matrix of conditional frequencies after 14 receipts. The [triple counts](read.py) give $T^2$ after 28. Use uniform weights on the nine reports. For each question $i=A,B,A+B,A-B$ let $Q_i$ project onto the mean-zero functions of its answer. Its entries are

$$
Q_i(x,y)=(3[\,i(x)=i(y)\,]-1)/9.
$$

Any two different questions give all nine pairs of values once. Thus the projections are mutually orthogonal, each has rank two, and together with the constant projection $J$ they sum to identity. The measured frequencies give

$$
T=J+\tfrac7{16}Q_A+\tfrac1{16}Q_B+\tfrac14(Q_{A+B}+Q_{A-B}).
$$

The old independent control has $1/16$ on both mixed questions. These are also the normalized correlations of any nonconstant centred question. Uniform starts and fresh independent tickets across commands define a stationary, reversible chain because $T$ is symmetric and stochastic. The reflection through a reading gives the squared norm of the conditional mean on that reading. Between readings it gives the quadratic form of $T$ on the same mean. Both are nonnegative by the displayed decomposition. This statement concerns the enrolled chain.

## A finite test at seven receipts

Suppose a stationary extension with the same nine possible readings every seven receipts passes reflection positivity through and between observations. No Markov hypothesis is needed. Let $F_j$ be the conditional frequency matrix at lag $j$ on that grid. Uniform weights, time reversal and the measured cuts require symmetric matrices with $F_0=I$, $F_2=T$, $F_4=T^2$. Set $S=F_1$, $V=F_3$.

Apply each reflection to linear combinations of functions of single readings at the successive offsets from the reflection. Up to the constant weight $1/9$, the required positive semidefinite matrices are

$$
\begin{pmatrix}I&S&T\\ S&T&V\\ T&V&T^2\end{pmatrix},
\qquad
\begin{pmatrix}S&T\\ T&V\end{pmatrix}.
$$

For the first, $(-Tf,0,f)$ has zero quadratic form for every $f$, so the full matrix annihilates that vector. Hence $V=ST=TS$ by symmetry. The upper block gives $S^2\le T$. Diagonalize the commuting symmetric matrices. Each scalar pair $s,t$ in the second matrix obeys $s\ge0$ and $s^2t\ge t^2$. All $t>0$, forcing $s=\sqrt t$. Thus $S$ must be the unique positive square root of $T$.

For $x=(0,0)$ and $y=(1,0)$ only question B agrees. Substituting the square roots of the four coefficients gives

$$
S(x,y)=(1-\sqrt7/4+2/4-1/2-1/2)/9=(2-\sqrt7)/36 <0.
$$

A conditional frequency cannot have this value. Operator positivity at the measured cuts permits a formal square root. It does not ensure entrywise nonnegative frequencies between them.

## Could independent timing noise rescue a common calibration?

Assume a fixed nonnegative self-adjoint generator $H$ acting on a Hilbert space and a fixed isometric embedding $U$ of the nine-report space. The hypothesis is that the first and second lag matrices are $U^*KU$ and $U^*K^2U$, where $K$ is the average of $\exp(-tH)$ over a common distribution of independent, identically distributed nonnegative intervals $t$, independent of the process. Require positive probability of positive duration. An equilibrium reversible Markov process with hidden variables is included by lifting functions of the report to the full probability space.

The measured identity at lag two gives

$$
\|(I-UU^*)KUf\|^2=\langle f,(T^2-T^2)f\rangle=0.
$$

Consequently $KU=UT$. The Laplace average $\phi(E)=\mathbb E[\exp(-t E)]$ is strictly decreasing. By the spectral theorem each lifted contrast with eigenvalue $r_i$ therefore lies at a single generator value $E_i$ with $\phi(E_i)=r_i$.

* **Across the two drives.** If only the distribution of duration changes, both $H$ and $U$ must stay fixed. In the independent control B and the mixed questions have equal decay, so their $E_i$ must be equal. The new enrollment splits them. This contradicts the hypothesis even without a classical stochastic interpretation of $H$.
* **The paired drive alone.** For a reversible Markov model every $U^*\exp(-uH)U$ must have nonnegative entries for each positive deterministic duration $u$. Write $E_C$ for the common mixed value. We have $E_A<E_C$ and $r_B=r_C^2$. Since $\phi(2E_C)\ge\phi(E_C)^2$ by nonnegative variance, $E_B\ge2E_C$. At the same off-diagonal entry $(x,y)$ used above the derivative at $u=0$ is $(E_A+2E_C-2E_B)/9<0$. Its initial value is zero, so it becomes negative. No such equilibrium reversible Markov model exists even with hidden variables and this timing noise.

The argument allows no correlations between the duration and the input, no change of the detector embedding between the two drives in the first comparison, and no time-odd transformation of the questions. The actual controller changes the distribution of command pairs. Ordinary discrete stochastic dynamics remain viable. A cosine of one undamped frequency on a uniform reading grid would require $C(2)=2C(1)^2-1$ instead of the measured $C(1)^2$. Broader oscillatory laws, time-dependent controls and history-dependent waits are separate possibilities.
