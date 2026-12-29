# How much shared memory does a chain need?

**A fixed number of private alternatives across a cut fails as the chain grows.** Even giving each contact unlimited independent randomness fails from five homes onwards if the preparations use only incident sources. These two limits concern exact joint predictions. A [five-home preparation](FIVE.md) attains the first limit and escapes the second by sending two reports before the probes.

These are restrictions on experimental Janus Balance under the assumptions below. Janus is the reference candidate and the final law is unknown. The argument does not assign physical distances to contacts.

## 1 · A proposed reference and its cost

Fix the public history immediately before fresh probes, including every public sign used for scoring. On an open chain of $N$ spin factors suppose the faithful joint reference has, up to a scalar,

$$
\log\rho=H=\sum_{j=1}^{N-1}h_j P_j,\qquad P_j=X_j Z_{j+1}.
$$

All $h_j$ are real and nonzero. This covers two orthogonal axes at each interior home by a local choice of frame, including arbitrary signs. Absorb signs in the axes so $h_j>0$. There are no other terms. Other homes, if present, must leave this reference on the selected chain. The [full trivalent proposal](TRIVALENT.md) is a different question.

Consider the matrix whose rows list products of questions on the first $k$ homes, columns those on the rest, and entries the mean products of their answers. Include the constant question. Use independently chosen settings spanning the local matrix spaces. [Native sharp questions](DERIVATION.md) suffice by linear reconstruction. This matrix has the same rank as the expansion of $\rho$ in any two local matrix bases across the cut.

If given a label with $D$ possible values the two sides reply independently and locally, the matrix is a mixture of at most $D$ outer products. The label distribution must precede the settings. All communication crossing the cut after that point would require a separate model. This allows arbitrary behaviour within each side. It places no spin constraint on replies at fixed label.

**Claim.** The rank is exactly $2^{\min(k,N-k)}$. Thus the number of shared label values must be at least that large. This is a bound on support size, not entropy, total storage or the bits transmitted in one pulse.

### Proof by changing the question

We use [anticommuting generators](https://arxiv.org/abs/quant-ph/0404180) and the [positivity of minors of a tridiagonal flow](https://arxiv.org/abs/1802.09590). Here are the steps in the finite chain. Reverse the order if necessary so the left side has at least as many homes as the right, of size $m$.

Put $\gamma_j=Y_1\cdots Y_{j-1} Z_j$. They anticommute and square to identity. Then $P_j=i\gamma_j\gamma_{j+1}$. On the right each generator factors as $L\otimes\eta_j$, where $L$ is the product of all left $Y$ matrices and $\eta_j$ starts its string on the right. Right products of distinct $\eta_j$ in increasing order give $2^m$ independent matrices. Each nonempty product is traceless by its last factor, so different products are orthogonal. The right factors of $W=\exp H$ lie in this span by expansion in words.

Let $S$ be skew with upper neighbour entries $h_j$ and other upper entries zero. The commutator with $\gamma_j$ gives

$$
W\gamma_j=\sum_i B_{ij}\gamma_i W,\qquad B=\exp(2iS).
$$

The block of $B$ with right rows and left columns has full row rank. Indeed conjugating $iS$ by the diagonal phases $(-i)^{j-1}$ gives the real symmetric tridiagonal $T$ with positive neighbour entries $h_j$. On ordered subsets of size $m$, the minors of $\exp(tT)$ evolve from the identity by moving one index to an empty adjacent place with that positive coefficient. This follows by differentiating each row of a minor. A collision gives zero and an allowed move requires no reordering. Every subset reaches every other by such moves. The exponential series on this connected graph gives strictly positive entries for $t>0$. In particular the required minor at $t=2$ is nonzero.

Let $V$ be the space of right matrices obtained by applying any linear functional on the left of $W$. For $j$ on the left, both $W\gamma_j$ and the terms $\gamma_i W$ with $i$ on the left have right spaces contained in $V$. By the full row rank, each $(L\otimes\eta_i)W$ for right $i$ does too. As $L$ is invertible, $\eta_i V\subset V$. The space contains the positive definite partial trace of $W$. Multiplying this invertible matrix by the $2^m$ right products gives $2^m$ independent elements of $V$. This attains the upper bound. Normalizing $W$ leaves the rank unchanged.

On the [four-home path](FOUR_PROOF.md) the two values of the shared rectangle choice and two values of the inner sign give exactly four possibilities across the middle. Removing either would require some other shared resource. For longer paths finite resolution matters. If an estimated table has error at most $\delta$ in Frobenius norm, only singular values above $\delta$ force a rank lower bound from that estimate. Tiny nonzero strengths can make the exact rank arbitrarily hard to see.

## 2a · Why separate private sources fail even with unlimited memory

Use the signed products on the first and last contacts. Suppose the private sources are independent **conditional on the fixed public history**, one per contact with any alphabet, plus independent local randomness. Each fresh reply uses only its setting and incident sources. For $N\ge5$ the two products depend on disjoint sources. Their covariance is zero. One may estimate it from repeated product comparisons, using linear combinations of native settings as in the [agreement test](TRIVALENT.md).

**Claim.** Under the proposed log this covariance is strictly negative for odd $N\ge5$ and strictly positive for even $N\ge4$, with the signs of the coefficients absorbed in the products.

Write $C_{ij}=\langle i\gamma_i\gamma_j\rangle$ for $i<j$. Orthogonally reduce $S$ to skew blocks of strengths $\lambda$. In that frame the normalized exponential is proportional to the product of factors $I+i\tanh(\lambda)\gamma'_a\gamma'_b$ over the blocks. Products of distinct generators are traceless, including in an odd chain. Thus $C$ extended by antisymmetry is $-i\tanh(iS)$. The four-index expectation is the signed sum over pairings. In block coordinates this follows by expansion since only unions of whole pairs survive. Applying the same rotation to the alternating four-index expression proves it in the original coordinates. Consequently

$$
\operatorname{Cov}(P_1,P_{N-1})=-C_{1,N-1}C_{2,N}+C_{1,N}C_{2,N-1}.
$$

Each $C_{ij}$ is zero for even separation and strictly positive for odd separation. To see the strict sign use the same diagonal phases as above. At separation $d=j-i$ the entry equals $-i\,i^d(\tanh T)_{ij}$. Even separations vanish by bipartiteness. For odd separations use

$$
\tanh x=2\sum_{l\ge0}\frac{x}{x^2+w_l^2},\qquad w_l=(l+1/2)\pi .
$$

Indeed expand $\sinh(x(1-t))/(x\cosh x)$ on $0\le t\le1$ in the cosines of frequencies $w_l$. Two integrations by parts give coefficients $2/(x^2+w_l^2)$ using the derivative $-1$ at zero and the value zero at one. The series converges absolutely. Evaluate at zero and multiply by $x$, extending by continuity.

Each matrix summand before the factor two is the real part of $(T+iw_l I)^{-1}$. In entry $i,j$ the cofactor gives $(-1)^d h_i\cdots h_{j-1}$ times the determinants strictly before $i$ and after $j$, divided by the full determinant. A consecutive block of length $r$ has determinant $i^r$ times a positive number by the two-term determinant recurrence. Thus for odd $d$ the phase is $(-1)^d i^{-d-1}$, cancelled by the phase in $C$. Every term contributes strictly positively. Exactly one product in the covariance remains, proving the claim.

## 2b · What must change

The preparation must connect the two comparisons somehow. For example, with independent vertex inputs and a radius $r$ of dependence on the path, the end products are independent when $2r<N-3$. This bound counts possible dependencies, not elapsed time. Conditioning on a history that couples the sources can break independence. A path through other homes, shared environmental variation, selecting runs after the probes or a different response algebra would also change the test.

The [five-home construction](FIVE.md) uses public comparisons to make the two interior choices dependent under conditioning while preserving their hidden variation. It still requires a supplied preparation. The [checks](test_five.py) compare the ranks, covariance signs and severed chains against independent spin matrices for two through seven homes. Neither bound identifies autonomous evolution or a physical clock.
