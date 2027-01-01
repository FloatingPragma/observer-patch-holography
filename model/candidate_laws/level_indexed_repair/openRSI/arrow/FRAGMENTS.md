# How much of the environment must a reader collect?

**[PC-000313](https://openrsi.foundation/openrsi-physics/commons/p/PC-000313/) · 2a · Supplied spin model.** Alice collects a set of complete cells and tries to identify the sign of pointer T. Bob tries on a disjoint set. Even if each knows the initial label vector and can measure all collected cells together, **at most one of them can achieve 90% success** for a typical vector at large even $N$. One cell beyond half the environment suffices. A detector with no information about the vector has only a fair guess on average, even with all the cells.

## The reading and the threshold

Use the [three-pointer preparation](README.md). Condition on either known sign of R in the $Z$ basis. Undo the cellwise encoding and the common rotation. The $A_S$ registers carry the separate S signal. They add the same independent factor under either T sign. For a set $A$ of $k$ cells, the two relevant states up to a known common unitary are

$$
 \rho_A=\operatorname{Tr}_{A^c}|\psi\rangle\langle\psi|,\qquad
 U_A\rho_A U_A^\dagger,\qquad
 U_A=\bigotimes_{j\in A}e^{2ig_jt Z_j}.
$$

Take equal sign priors. Write $D_A(t)$ for half the trace norm of the difference, so optimal success is $(1+D_A)/2$. The detector may depend on $\psi$, $A$ and $t$. The random label vector is uniform on the complex unit sphere of dimension $2^N$. Use either of these dimensionless time windows.

* For $g_j=1+(j-1/2)/N$, use $32\le t\le N/8$ with R known. A discarded R requires the additional estimate and shorter window in the [main analysis](README.md).
* For $g_j=1$, use $\pi/8\le t\le3\pi/8$. This is the two-qubit cell model of [Qian and Yu](https://github.com/QingyunQian/OpenProblemHunter/blob/a3c0c27dfad841700ddf124be3995add50d8ac75/problems/PC-000313-extension/proof.md), who exclude typical records through $N/16$ cells. Their pointer is the one being guessed.

Set $a=2^k$, $b=2^{N-k}$ and $r=a/b$. Uniformly over all sets and times in the stated window, as $N$ grows,

$$
 D_A(t)=D(r)+o(1),\qquad
 D(r)=\frac2\pi\int_0^{\min(1,r/2)}
         (1-2u/r)\sqrt{(1-u)/u}\,du
$$

in probability. A fixed number of cells relative to half therefore gives the following limits.

| Cells collected | Trace distance | Best success |
|---|---:|---:|
| $N/2$ | $1/4+1/\pi$ | $5/8+1/(2\pi)$ |
| $N/2+1$ | $7/8$ | $15/16$ |
| $N/2+2$ | $31/32$ | $63/64$ |

Losing or gaining a diverging number of cells relative to half sends the distance to zero or one respectively. Two disjoint readers cannot each have more than half the cells. This statement permits choosing the sets with full knowledge of the calibration. It concerns one collective measurement per chosen set. On the equal-coupling product control $\psi=|{+x}\rangle^{\otimes N}$, every two-cell set gives $D_A=\sqrt{1-\cos^4(2t)}\ge\sqrt3/2$ through the whole window. Thus $N/2$ disjoint readers reach 90% there.

## Why correlated branches give the independent-state curve

The independent case is established. See [Mejía, Zapata and Botero, Corollary 2](https://arxiv.org/pdf/1511.07278#page=11), [Puchała, Pawela and Życzkowski](https://arxiv.org/abs/1507.05123) and [Telles de Miranda and Micklitz](https://arxiv.org/abs/2210.03213). Here the two inputs have exactly the same spectrum and use the same random vector. We show why the curve nevertheless applies.

Fix $k-N/2$ and let $\operatorname{tr}_a$ denote normalized trace. We first bound $|\operatorname{tr}_a U_A|=\prod_{j\in A}|\cos(2g_jt)|$. The equal-coupling bound is $2^{-k/2}$. For the varying couplings, the geometric sum at $h=4,8$ gives

$$
 \left|N^{-1}\sum_{j=1}^N e^{ihg_jt}\right|
 \le \frac{1}{N\sin(ht/(2N))}\le\frac4{ht}.
$$

Indeed $ht/(2N)\le1/2$. Expanding the fourth power of cosine, the mean of $\cos^4(2g_jt)$ is at most $3/8+9/(16t)\le13/32$. By the arithmetic-geometric mean inequality the product is at most $(13N/(32k))^{k/4}$. Both bounds vanish uniformly.

Let $G$ be an $a$ by $b$ matrix of independent standard complex Gaussians and $W=GG^\dagger/b$. Normalizing the vector of entries gives $a\rho_A=W/\operatorname{tr}_a W$. For the mean distance the cost of omitting this normalization is bounded by $\mathbb E|1-\operatorname{tr}_a W|\le1/\sqrt{ab}$. Write $U=U_A$. In a moment of $W-UWU^\dagger$, give each of the $p$ factors a color $z_i=0,1$ according to its term. After cyclically moving the first power of $U$ to the end the unsigned word has factors $W D_i$, $D_i=U^{z_{i+1}-z_i}$ with circular indices.

Pairing Gaussian entries with conjugates gives, for $\gamma=(1\,2\,\ldots\,p)$,

$$
 \mathbb E\operatorname{tr}_a(W D_1\cdots W D_p)
 =\sum_{\sigma\in S_p}
 b^{\#\sigma-p} a^{\#\tau-1}
 \prod_{C\ \mathrm{cycle\ of}\ \tau}\operatorname{tr}_a\!\left(\prod_{i\in C}D_i\right),
 \qquad \tau=\sigma^{-1}\gamma .
$$

Here $\#$ counts cycles. Pair conjugate $i$ with entry $\sigma(i)$. Column indices are constant around $\sigma$, while the row contractions follow $\tau$. For two independent Gaussian matrices, only pairings preserving color survive, with all $D_i$ replaced by identities.

Make a bipartite graph with one vertex per cycle of $\sigma$ or $\tau$. Each index $i$ is an edge between its two cycles. The graph is connected since $\sigma\tau=\gamma$. Consequently $\#\sigma+\#\tau\le p+1$ and terms with strict inequality vanish at fixed $r$. In the equality case the graph is a tree. Mark edge $i$ by $z_{\sigma(i)}-z_i$. Marks sum to zero around each $\sigma$ vertex. Around a $\tau$ vertex their sum is precisely the exponent of $U$ in its trace, since $\sigma\tau(i)=i+1$.

If any marks are nonzero, their edges form a nonempty forest. A leaf must be a $\tau$ vertex, so one trace contains $U$ or $U^\dagger$ alone and vanishes in the limit. If every mark is zero the pairing preserves color and every trace is one. This proves equality of limiting expected moments with the independent case.

At every fixed order the pairing sums are uniformly bounded. The independent Wisharts have the compactly supported difference law of Mejía, Zapata and Botero in the limit. Their normalization by the two random traces changes the expected mean absolute eigenvalue displacement by at most $2/\sqrt{ab}$, by the trace-norm bound on Hermitian eigenvalue differences. The higher even moment bounds give uniform integrability at each fixed order. Thus the expected eigenvalue distributions in the correlated case converge by moments to that same compactly supported law, including convergence of the absolute first moment. Half that moment is equation (22) of Mejía, Zapata and Botero with their $c=r$. Substitution $u=\sin^2\theta$ gives the integral above, including $D(r)=1-1/(2r)$ for $r\ge2$.

The argument holds along every choice of sets and times at fixed offset, giving uniform convergence of means. Each distance is 2-Lipschitz in the initial vector by trace-distance contraction and at most $4N$-Lipschitz in $t$ by the generator norm. [Lévy's lemma](https://arxiv.org/pdf/quant-ph/0407049#page=5) bounds deviations above $1/N$ by $C\exp(-c_0 2^N/N^2)$ for positive constants $C,c_0$. A union bound covers all $2^N$ sets and a time mesh of spacing $N^{-2}$. Finally distance is monotone under adding cells. For any desired tolerance, apply the fixed-offset result between two fixed offsets where $D$ is within that tolerance of zero and one. Inclusion bounds all smaller and larger sets.

## What calibration costs

Fix the time and a set of cells independently of the hidden vector. Give the reader one trial with an answer required on every run. A choice of set that reveals calibration information must also be charged to the program. Average performance over the hidden Haar vector. The only information about it besides the collected cells is an optional program prepared independently of the trial conditional on $\psi$, with no dependence on the pointer sign. This is a resource assumption. It excludes extra correlated side information. Without a program the two averages are identical.

**Quantum program.** Put $L=ab=2^N$. If the program has dimension $d$ and density $\sigma_\psi$, define

$$M=\mathbb E_\psi[\sigma_\psi\otimes(\rho_A-I/a)].$$

For any traceless Hermitian Hilbert–Schmidt orthonormal basis $F_i$ on the fragment's label space, $x_i=\operatorname{Tr}(F_i\rho_A)$ have covariance $\delta_{ij}/[a(L+1)]$. This follows by tracing the two-copy identity $\mathbb E(|\psi\rangle\langle\psi|)^{\otimes2}=(I+\mathrm{Swap})/[L(L+1)]$. Center the program at $\bar\sigma=\mathbb E\sigma_\psi$. Bessel's inequality applied to its centered entries gives

$$
 \|M\|_2^2=\sum_i\|\mathbb E(\sigma_\psi x_i)\|_2^2
 \le\frac{\mathbb E\operatorname{Tr}(\sigma_\psi-\bar\sigma)^2}{a(L+1)}
 \le\frac{1-1/d}{a(L+1)} .
$$

The two joint averages differ by the difference of two unitary conjugates of $M$. Their trace distance is at most $\|M\|_1\le\sqrt{ad}\|M\|_2\le\sqrt{(d-1)/(L+1)}$. Thus any fixed advantage over guessing requires at least $N-O(1)$ program qubits, even with all cells.

With full collection, $m$ independently prepared copies of the first candidate suffice for linear cost in qubits at any fixed target success below one. Guess the first sign on a projection of the $m+1$ registers onto their symmetric subspace. For the second sign that projection passes with probability $(1+m|\langle\psi|U|\psi\rangle|^2)/(m+1)$ by averaging permutations. The mean squared overlap is $(1+L|\operatorname{tr}_L U|^2)/(L+1)=o(1)$ for the full rotation. Thus five copies give limiting success $11/12$. The preparation supplies these copies.

**Classical program.** With $J$ messages there are $J$ fixed binary tests. Each difference of acceptance probabilities is centered and 2-Lipschitz in $\psi$. The same concentration bound at any fixed positive deviation, summed over messages, requires $\log J=\Omega(L)$ for fixed average advantage. Indeed the largest absolute difference is bounded by one, so fixed mean advantage requires positive probability of fixed deviation. Conversely an $\eta$-net of the unit sphere has at most $(1+2/\eta)^{2L}$ points by packing disjoint balls. Sending the nearest point lets the decoder use its optimal effect with success loss at most $2\eta$, by trace-distance contraction. This gives order $2^N$ classical bits at fixed accuracy. Both program comparisons permit arbitrary joint measurements and charge only the program size.

[Exact and numerical checks](fragment.py) cover the pairing argument through sixth order, the integral, the uniform trace bound and the program controls. Run `python3 -IBS fragment.py`. The conclusions concern these preparations and detectors. The spin dynamics, time parameter and Haar ensemble are supplied. Establishing such a record mechanism on the OPH reference law is a separate question.
