# A stronger loss bound with a spare label

**2a · [PC-91725](https://github.com/OpenRSI-Foundation/physics-commons/issues/17990) · $2\le k<n$.** For uniformly chosen length-k injections over n letters, let the distinct local pure signals have common real overlap $0<s<1$. Keep [the same joint optimum](README.md) and [the partial transpose test](GAP.md#the-exchange-test). Every measurement positive under partial transpose at one fixed laboratory, including every fully separable measurement, satisfies

$$
\boxed{\displaystyle
a^2-P\ \ge\
\frac{s^6(1-s)^{3k+1}}{4096\,m R^2\,k^2(n-1)(n-k)} .}
$$

Here $m=n!/(n-k)!$ and R is the common row sum of the injection Gram matrix. In particular one may replace R by m, or use the smaller explicit value
$$
R=\sum_{j=0}^k \binom kj s^{k-j}(1-s)^j \frac{(n-j)!}{(n-k)!}.
$$
Expand each local overlap as $s+(1-s)\mathbf1_{\rm equal}$. Fixing j equalities leaves the displayed number of injections. This sharpens the elementary [earlier bound](GAP.md) by testing all residual inputs at once and counting forbidden exchanges in the coefficient array. The preparation and the set of permitted measurements are those of the discrimination problem.

## Test the other ports together

Write $Y=\sqrt G$, $d_0=(1-s)^{k/2}$, $p_f$ for the orthonormal joint detection vector and $X_g=Y_{gf}$ for a legal signal g. Fix a position i, and let $v_j$ be the contraction of $p_f$ against the local signal $\psi_j$ at that position. The remaining vector lives on the other ports. For every pair of injections g and h differing only at i, with respective local letters j and l, put
$$
D_*=\max\|X_g v_l-X_h v_j\| .
$$
The maximum includes every such pair and position. The exchange proof in [GAP.md](GAP.md#the-exchange-test) gives
$$
D_*\le 2\sqrt{2(a^2-P)/(a\lambda_{\min}(Y))}.
$$
Indeed test the two matrix elements there with $\psi_l\otimes r$ and $\psi_j\otimes r$ on the right, where r is **any** common unit vector on the other laboratories. Partial transpose exchanges only the displayed local letters. The row error estimates need just the legal signal on the left. Take the supremum over r. As there, simultaneous position and alphabet relabelling preserves f and moves the exchange to the fixed site. No extra input is admitted to the guessing game.

Let h now denote the common entry $X_g$ for a single edit from f to an unused letter. In the column of Y at f, the norm outside its image class is at least $s/2$. Indeed another column with one letter changed has inner product s with it. Splitting over the first image class and its complement bounds that inner product by twice the common outside norm. Some injection using a spare therefore has $|X_g|\ge\rho=s/(2\sqrt m)$. Swap its unused letter into f and test with its remaining ports. This gives $a\rho\le D_*+|h|$.

At each position, the rows $h v_j$ are within $D_*$ in norm of multiples of $v_{f(i)}$. For unused j use $a v_j-h v_{f(i)}$ and $|h|\le a$. For an old letter from a different position first replace its original occurrence in f by a spare, giving an injection with entry h. Exchanging at i now gives the required multiple. The original row needs no change. Applying the inverse local signal matrix to this array of rows preserves rank at most one and costs at most $(1-s)^{-1/2}$ in norm. Consequently every flattening of $h p_f$ along a single laboratory lies within $K D_*$ of rank one in Frobenius norm, where $K=\sqrt{(n-1)/(1-s)}$.

## How far the coefficients must be from rank one

As in [the spare-label proof](GAP.md#with-a-spare-label), the coefficients of $p_f$ in the full product signal basis are the column $U=Y^{-1}e_f$ on injections, extended by zero. Since $\|Ye_f\|=1$ and $\langle Ye_f,U\rangle=1$, we have $\|U\|\ge1$. For this calculation draw an injection with probabilities $|U_g|^2/\|U\|^2$. This auxiliary distribution describes coefficients only. Put $\delta=\Pr(g\ne f)$. Put $w=U/\|U\|$. The orthogonal residual of $e_f$ to w has squared norm $\delta$. Applying Y to this residual preserves the component of $Ye_f$ outside the image class of f since $Yw$ is proportional to $e_f$. Hence
$$
s/2\le\|Y\|\sqrt\delta=\sqrt{R\delta},\qquad
\delta\ge\frac{s^2}{4R}.
$$

Fix i. Call the probabilities of the original letter, a different old letter and a spare there $A,B,C$, respectively. Simultaneous permutations preserving f make these independent of i, and the letters in each of the last two classes equiprobable. Thus $B+C\ge\delta/k$. Draw two independent injections g and j from this coefficient distribution. The probability that the letter at i in g already appears **elsewhere** in j is
$$
p=2AB+\frac{k-2}{k-1}B^2+\frac{k-1}{n-k}C^2 .
$$
The original letter occurs elsewhere with probability B. For a different old letter, its original site in j supplies A and each of the other $k-2$ sites supplies $B/(k-1)$. For a spare use the $k-1$ other sites. Occurrences are disjoint within an injection.

In all cases $(n-k)p\ge\delta^2/k^2$.

* If $A\ge1/2$, use $2AB+C^2\ge(B+C)^2$ since $2A\ge B+2C$.
* If $A,B\le1/2$, then $(1/2-A)(1/2-B)\ge0$ gives $2AB+C^2\ge1/2-C+C^2\ge1/4$.
* If $B>1/2$, necessarily $k\ge3$. Indeed at $k=2$ an old letter out of place requires either the swapped injection or a spare on the other port. The swapped injection has coefficient magnitude at most $U_f$ by positivity and equal diagonals of $Y^{-1}$. Thus $B\le A+C$, excluding this case at two. For $k\ge3$ the middle term alone exceeds $1/8\ge1/k^2$.

On each counted event the two entries in the normalized coefficient array define opposite corners of a two-by-two minor. They are in distinct rows and columns because one swapped word has a repeated letter. The opposite product is zero. Thus the event probability is at most twice the sum of squared minors. A nonzero minor used here has only one nonzero diagonal product and the two entries can be drawn in either order. For squared singular values $\lambda_i$ in descending order with sum one, the sum of squared minors is $\sum_{i<j}\lambda_i\lambda_j\le1-\lambda_1$ by Cauchy–Binet. The last quantity is the squared distance to rank at most one.

Rescaling by $\|U\|\ge1$ and applying the local signal matrices to the k indices loses at most the factor $d_0$ in this lower bound on distance. Indeed the inverse transformation preserves rank one and costs at most $1/d_0$. Hence a single-site flattening of $p_f$ has distance at least
$$
E=\frac{d_0 s^2}{4\sqrt2\,R k\sqrt{n-k}} .
$$
Combining $|h|E\le KD_*$ and $a\rho\le D_*+|h|$ gives $D_*\ge a\rho E/(K+E)\ge d_0\rho E/(2K)$. Use $a\lambda_{\min}(Y)\ge d_0^2$ in the exchange inequality to obtain the claimed constant.

[Exact controls](spare.py) check the counting and symmetry arguments on small injections, the row sum, and the improvement over the earlier elementary formula. The general proof does not rely on sampling the overlaps.
