# A quantitative gap from exchanging local inputs

**2a · [PC-91725](https://github.com/OpenRSI-Foundation/physics-commons/issues/17990) · [Sequence discrimination](README.md)**

For every fixed triple in the question a finite test gives an explicit lower bound on how much success is lost with separable measurements. The test compares two inputs to the same detector. One is always a possible signal. The other may repeat a label. This use of the detector's full domain adds no trial to the discrimination game.

Keep the notation $m=n!/(n-k)!$, $Y=\sqrt G$, $a=Y_{ff}$ and $p_f$ of the [joint optimum](README.md#what-an-optimal-detector-has-to-do). Put $d_0=(1-s)^{k/2}$. The full word Gram matrix is a tensor power with least eigenvalue $(1-s)^k$. Compression to the injections gives $Y\succeq d_0 I$, hence $a\ge d_0$.

**Bound.** For every separable measurement with success probability $P$,

$$
a^2-P\ \ge\ \frac{a\lambda_{\min}(Y)}{8}\,D^2
\ \ge\
\begin{cases}
\displaystyle\frac{s^6(1-s)^{5k}}{2048\,m^7 n^k},&k<n,\\[5pt]
\displaystyle\frac{s^{6n-2}(1-s)^{2n+6}}{6272\,m^6},&k=n .
\end{cases}
$$

The bounds also hold if all effects are positive under partial transposition on **one fixed laboratory for $k<n$**, or **one fixed pair of laboratories for $k=n$**. In particular, at full length even a laboratory jointly reading two ports and another jointly reading all remaining ports, restricted to local operations and classical messages between the two laboratories, cannot attain the optimum.

The last two bounds give a positive value using only elementary arithmetic. The first expression can be evaluated from the Gram matrix and finitely many entries, without optimizing any measurement.

## The exchange test

Fix one injection $f$. For all words $L$ define $X_L=\langle\Psi_L,p_f\rangle$, real by the Gram formula. Thus $X_g=Y_{gf}$ on injections. Let $D$ be the maximum of
$$
|X_g X_L-X_h X_K|
$$
over injections $g,h$ and any words $L,K$ such that $(h,K)$ results from exchanging the letters of $(g,L)$ at one position if $k<n$, or two positions if $k=n$. The same maximum works for every $f$ by symmetry. Both $g$ and $h$ must be legal signals. The other word on either side can be any input.

Choose local bases making all $\psi_i$ real, possible from the positive real square root of their Gram matrix. Average the measurement over alphabet permutations with corresponding relabelling of guesses. These are real local orthogonal transformations here. Write $M_f$ for the resulting effects and $M_f^\Gamma$ for their partial transposes on the fixed subset of laboratories. Separable effects satisfy the stated positivity condition since transposition preserves positivity of each local factor. More generally averaging preserves the condition because partial transposition commutes with these real local conjugations. Both families are measurements, covariant under alphabet permutations, with the original success probability. Indeed every real product signal projector is unchanged by partial transposition.

Any exchange in $D$ can be moved to the fixed subset by permuting positions and correspondingly relabelling the letters under $f$ so as to fix $f$. This preserves all the $X$ entries and requires no symmetry of the detector under permutations of laboratories. On that subset the definition of partial transposition gives
$$
\langle\Psi_g,M_f\Psi_L\rangle=\langle\Psi_h,M_f^\Gamma\Psi_K\rangle.
$$
We bound the error of using $|p_f\rangle\langle p_f|$ in their place.

Write $P_{\mathcal H}$ for the signal projection. In the $p$ basis put $E_f=P_{\mathcal H}M_f P_{\mathcal H}$ and $\ell=\sum_{j\ne f}(E_f)_{jj}$. Symmetry makes $\ell$ independent of $f$. Completeness then gives $\operatorname{tr}E_f=1$, $(E_f)_{ff}=1-\ell$. The joint optimality slack
$$
Z_f=aY-Ye_fe_f^*Y
\ \succeq\ a\lambda_{\min}(Y)(I-e_fe_f^*)
$$
follows since $z^* Z_f z=a\min_c(z-ce_f)^*Y(z-ce_f)$. Thus $a^2-P\ge a\lambda_{\min}(Y)\ell$. Since $M_f^2\preceq M_f$,
$$
\|(M_f-|p_f\rangle\langle p_f|)P_{\mathcal H}\|_{\rm HS}^2
\le\operatorname{tr}E_f-2(E_f)_{ff}+1=2\ell.
$$
The same estimate applies separately to $M_f^\Gamma$, with its own $\ell$ bounded by the same $(a^2-P)/(a\lambda_{\min}(Y))$. The two matrix elements in the exchange each have a unit signal on one side and an arbitrary unit word on the other. Thus $D\le2\sqrt{2(a^2-P)/(a\lambda_{\min}(Y))}$ as claimed.

## With a spare label

Take $k<n$ and $\rho=s/(2\sqrt m)$. Some $g$ of different image from $f$ has $|X_g|\ge\rho$. Indeed the norms of the parts of the columns of $Y$ outside their own image classes are identical. The inner product of two columns whose labels differ in one position is $s$. Splitting the sum into the first image class and its complement bounds $s$ by twice that outside norm since each column has norm one.

All single changes of $f$ to an unused label have the same entry $h$ in this column by symmetry. Start the exchange with the injection $f$ and the word $g$ just found. Move one of its unused letters into $f$ at that position. The result on the first side is still an injection. Even if the other resulting word repeats labels its overlap has magnitude at most one. Hence
$$
a\rho\le D+|h|. \tag{1}
$$

For every position $i$, flatten $X$ into a matrix with rows indexed by its $i$th letter and columns by the remaining word. Then $hX$ is entrywise within $D$ of a rank-at-most-one matrix. To see this, write $L'$ for $L$ with position $i$ reset to $f(i)$.

* For an unused letter at $i$, $|aX_L-hX_{L'}|\le D$ by exchanging it with the letter in $f$. Multiply by $h/a$, of magnitude at most one by positivity of $Y$.
* For letter $f(j)$ with $j\ne i$, start the exchange from the injection obtained by sending $j$ to a spare label, leaving $i$ unchanged. Then $|hX_L-cX_{L'}|\le D$, where $c$ is the column entry for the injection after swapping at $i$. It is independent of the remaining letters of $L$.
* The row $f(i)$ needs no change.

Thus the approximation uses only multiples of the row $X_{L'}$. Let $U$ denote the coefficients of $p_f$ in the full word basis. On injections $U_g=(Y^{-1})_{gf}$ and elsewhere $U$ vanishes. Applying the inverse full Gram matrix to $X$ gives $U$. This tensor product of local matrices preserves rank at most one in every such flattening and has norm $d_0^{-2}$. Hence $hU$ is within Frobenius distance $KD$ of rank at most one in each flattening, with $K=n^{k/2}d_0^{-2}$.

Some $2\times 2$ minor of a flattening of $U$ has magnitude at least $b=(\rho/m)^2$. Indeed $U_f\ge1/\sqrt m$ since $\|Y\|\le\sqrt m$. At the preceding $g$ with $|X_g|\ge\rho$, the identity $(YY^{-1})_{gf}=0$ and the unit row norm force some $j\ne f$ to have $|U_j|\ge\rho/m$. If this injection places an old label in another position, use $f,j$ as the opposite entries in the minor along that position. Exchanging their letters there produces a repeated label in one word, giving a zero cross term. If $j$ uses a spare label, take a second injection obtained by permuting positions and correspondingly relabelling the old labels to preserve $f$, moving the spare to a different position. The coefficient remains $U_j$. Exchanging at its initial position again produces a repeated label. In either case the claimed minor follows.

The larger singular value of this submatrix of $U$ is at most $\|U\|_2\le d_0^{-1}$, using the vector norm of the full coefficient array. Thus its smaller singular value is at least $b d_0$. Testing the rank-one approximation on a unit null vector of the approximant yields $|h| b d_0\le KD$. With (1) this gives
$$
D\ge\frac{a\rho b d_0}{K+b d_0}
\ge \frac{s^3 d_0^4}{16 m^{7/2} n^{k/2}}.
$$

## With no spare label

Now $k=n$. Identify positions with their labels under $f$, so $f$ is the identity. Write $t$ and $b$ for the entries $X_g$ at any transposition and any three-cycle. These are well-defined by symmetry.

Choose $L$ with $n-1$ letters $x$ and one $y\ne x$ in position $j$. Denote $X_L$ by $A,B,C$ according as $j=x,y,$ or another label. For constants $\alpha>0$ and $\beta<0$,
$$
(A,B,C)=\alpha(s^n,s^{n-2},s^{n-1})+\beta(1,1,1).
$$
Indeed $v_g=\langle\Psi_g,\Psi_L\rangle$ has those respective powers of $s$ according to $g(j)$. On functions of $g(j)$ the matrix $G$ acts by constant diagonal and constant off-diagonal entries, by permutations of positions fixing $j$ and of the alphabet. Its eigenvalues on the constants and their orthogonal complement in this subspace are $\lambda_0>\lambda_1>0$. Their difference is $n$ times the common off-diagonal entry, at least $ns^2$ by a transposition. Consequently $X_L=(Y^{-1}v)_f$ gives $\alpha=1/\sqrt{\lambda_1}$ and $\beta=(1/\sqrt{\lambda_0}-\alpha)\operatorname{mean}(v)$. Since $\lambda_0\le m$ and $\operatorname{mean}(v)\ge s^{n-2}/n$,
$$
\alpha\ge1/\sqrt m,\quad -\beta\ge s^n/(2m^{3/2}),\quad
C^2-AB=-\alpha\beta s^{n-2}(1-s)^2\ge J:=\frac{s^{2n-2}(1-s)^2}{2m^2}.
$$

Take $x=1,y=2$. Exchange the positions of 1 and 2 in $g$ with the corresponding letters of $L$, initially putting the unique 2 of $L$ where $g$ has 1. Taking successively the three prefixes $123,321,132$ for $g$ with all later positions fixed gives
$$
|aA-tB|,\quad |tC-bB|,\quad |tA-bC|\le D.
$$
Multiplying the second and third expressions inside absolute values by $C$ and $B$ respectively and subtracting shows $|t|J\le2D$. Thus $|A|\le D(1+2/J)/a$.

Some $g\ne f$ has $|X_g|\ge s^2/(2\sqrt m)$ by the same column argument as before, using singleton classes and a transposition. Pick $j$ moved by $g$ and set $x=j$, $y=g(j)$. Start the unique $y$ of $L$ at position $g^{-1}(x)$. Exchanging both positions as above changes its overlap from $B$ or $C$ to $A$. Since both $B-A$ and $C-A$ are at least $s^{n-1}(1-s)/\sqrt m$, the exchange gives
$$
\frac{s^{n+1}(1-s)}{2m}
\le D+2|A|\le\frac{7D}{aJ}.
$$
Therefore $D\ge s^{3n-1}(1-s)^3 d_0/(28m^3)$. Substitution proves the stated full-length bound.

## Two exact examples

At $n=3$ and $s=1/2$ the [replay](gap.py) certifies success probability gaps greater than $6/100000$ at $k=2$ and $8/1000000$ at $k=3$. Run `python3 -IBS gap.py`.

The six Gram row sums are at most four. Thus $0\preceq I-G/4\preceq rI$ with $r=1-2^{-k-2}$. The series
$$
Y^{-1}=\frac12\sum_{j\ge0}\binom{2j}j 4^{-j}(I-G/4)^j
$$
has operator norm error at most $r^N/[2(1-r)]$ after $N$ terms since $\binom{2j}j\le4^j$. The overlap vector of any word with the six injections has norm below three. At $N=1024$ the resulting error on each $X_L$ is below $10^{-10}$. Rounding down to a grid of that spacing costs at most another $10^{-10}$. Since the exact overlaps have magnitude at most one, deducting $9\cdot10^{-10}$ from the largest computed exchange covers both products. The script uses integer and rational arithmetic and the bound $a\lambda_{\min}(Y)\ge2^{-k}$.
