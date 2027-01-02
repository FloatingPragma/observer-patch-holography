# One qutrit, two independent bits and a late parity choice

Let Alice receive uniformly random independent bits $x,y$. She sends one quantum system of dimension at most three to Bob, who then learns an independent uniform choice among $x,y,x\oplus y$ and must answer that single question. There is no other input-dependent channel and no preshared entanglement. An independent shared random seed is allowed. The exact largest mean success probability is **$7/8$**.

[The three readings at U](LATE.md) give an operational version of this question. The proof assumes a quantum message and the usual probability rule.

## Construction

Take three real unit vectors $p_i$ in a plane at mutual angles $120^\circ$, and a third direction $f$ orthogonal to the plane. Write $P_i=p_i p_i^*$. For question $i$ report 1 on effect $P_i$ and 0 on its complement.

For input 00 send $f$. All three answers are certain. For each of the other words there is a unique question $i$ whose answer is zero. Send the vector in the plane perpendicular to $p_i$. This gives the zero with certainty and each of the two ones with probability $3/4$. The mean is $(1+3(5/6))/4=7/8$.

## Upper bound

Work at a fixed seed. Label answers 0 and 1 by signs $+1$ and $-1$. The target sign triples are the four triples of product $+1$, each equally likely. Bob's three binary observables can be taken to have only eigenvalues in $\{+1,-1\}$, since the score is linear in each Hermitian contraction and one can round each eigenvalue to an optimizing endpoint. A constant answer on any question gives at most $(1/2+1+1)/3=5/6$. Thus in dimension three all three observables have form $\epsilon_i(2P_i-I)$ for rank-one projectors $P_i$. Smaller systems may be padded to three dimensions.

Put
$$
 S=\sum_i P_i,\qquad D_i=2P_i-S,\qquad
 s=\lambda_{\max}(S),\quad m=\lambda_{\min}(S).
$$
Optimizing each of the four preparations takes a largest eigenvalue. The identity terms cancel in their sum because each target sign is balanced. According as $\prod_i\epsilon_i=+1$ or $-1$, the mean probability is at most $1/2+B_\pm/12$, where
$$
 B_+=s+\sum_i\lambda_{\max}(D_i),\qquad
 B_-=-m+\sum_i\lambda_{\max}(-D_i).
$$

### Negative product

Write the eigenvalues of $-D_i=S-2P_i$ as $x_i\ge y_i\ge 1-x_i-y_i$. Its trace is one. On the two-dimensional kernel of $P_i$ its Rayleigh quotient is at least $m$, so $y_i\ge m$. Direct expansion gives
$$
 \sum_i\operatorname{tr}D_i^2
 =12-\operatorname{tr}S^2
 \le 12-m^2-(3-m)^2/2.
$$
For $g(x,y)=x^2+y^2+(1-x-y)^2$, the left side is at least $3g(\bar x,\bar y)$ by convexity. If $B_->9/2$, then $\bar x>3/2+m/3$ and $\bar y\ge m$. On this range $g$ increases in each argument. This contradicts
$$
 3g(3/2+m/3,m)-[12-m^2-(3-m)^2/2]
 =m(61m+24)/6\ge0 .
$$
The construction attains equality in this case.

### Positive product

Let $\lambda_i=\lambda_{\max}(D_i)$. Then $0\le\lambda_i\le1$, using a vector orthogonal to the other two ranges for the lower bound. If $s=1$ the claim is immediate. Otherwise take a unit top eigenvector $u$ of $S$ and choose the phases of $p_i$ so that $p_i^*u=\sqrt{s w_i}$ with $w_i\ge0$. Then $\sum_i w_i=1$, $w_i\le 1/s<1$, and $\sum_i\sqrt{w_i}p_i=\sqrt{s}u$. Put $z_i=w_i/(1-w_i)$. By Cauchy–Schwarz,
$$
 \sum_{j\ne i}P_j\succeq v_i v_i^*,\qquad
 v_i=\frac{\sqrt{s}u-\sqrt{w_i}p_i}{\sqrt{1-w_i}}.
$$
Thus $D_i\preceq P_i-v_i v_i^*$. On a two-plane containing $p_i,v_i$ this last difference has trace $-(s-1)(1-z_i)$ and determinant $-s[1-(s-1)z_i]\le0$. Its smaller eigenvalue is nonpositive, and its larger is at least $\lambda_i$. Evaluating its characteristic polynomial at $\lambda_i$ therefore gives
$$
 \frac{(1-\lambda_i)(s+\lambda_i)}{s-\lambda_i}
 \ge (s-1)z_i .
$$
The left side as a function of $\lambda$ is concave on $[0,1]$, since it is $\lambda+2s-1-2s(s-1)/(s-\lambda)$. Also $\bar z\ge1/2$ by convexity of $w/(1-w)$. Hence Jensen gives
$$
 \bar\lambda^2+\frac{s-1}{2}\bar\lambda-\frac{s(3-s)}2\le0 .
$$
This polynomial increases on the nonnegative axis. At $3/2-s/3$ its value is $(16s^2-57s+54)/36>0$ by the negative discriminant. Thus $B_+<9/2$. Averaging over an independent seed preserves both bounds.

The equality conditions of the negative-product calculation force $m=0$ and the other eigenvalues of $S$ both equal to $3/2$. In particular all three rank-one effects lie in a plane. The Gram matrix of their unit directions is $3/2$ times a rank-two projection with diagonal $2/3$ before scaling, so all squared overlaps are $1/4$. Rephasing makes the kernel vector of this Gram matrix $(1,1,1)/\sqrt3$, fixing the trine up to a unitary. Nor can an unrounded optimal observable have an interior eigenvalue. Round the other eigenvalues optimally while holding the preparations fixed. Both signs on this remaining eigenvalue would then preserve optimality by linearity. Either one choice gives a constant answer or the two choices have opposite orientation products, both impossible. The four maximizing preparation eigenspaces for a trine are one-dimensional. Independent shared randomness can distribute the same average uniformly over words and questions by translating the two-bit input and permuting the three nonzero linear forms, with the corresponding output corrections.
