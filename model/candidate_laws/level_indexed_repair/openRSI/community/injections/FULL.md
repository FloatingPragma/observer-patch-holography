# Two exchanges at full sequence length

**2a · [Physics Commons PC-91725](https://github.com/OpenRSI-Foundation/physics-commons/issues/17990) · $k=n\ge3$.** Each of the $n$ labels occurs exactly once, in uniformly random order. The local unit vectors $\psi_i\in\mathbb C^n$ have common inner product $0<s<1$ between distinct labels. A measurement guesses the entire permutation. With $m=n!$, its success probability $P$ satisfies
$$
\boxed{\displaystyle P_{\rm joint}-P
\ \ge\ \frac{s^{2n+4}(1-s)^{n+4}}{512\,m^4}}
$$
whenever every effect stays positive under partial transposition on one fixed pair of ports. Every separable effect has this property because transposing its selected local factors preserves positivity. Local operations and classical communication without shared entanglement give sums or mixtures of product effects. The bound thus holds for their supremum over finite protocols with arbitrarily many rounds. For $n=3$ and $s=1/2$, one explicit exchange gives a loss **greater than 0.000046**.

This strengthens the full-length estimate in [the exchange argument](GAP.md). The two comparisons below use the same two possible signals and different repeated-label inputs. Those inputs test the same complete detector. They have zero prior probability in the game.

## From two matrix elements to success probability

For any word $L$ let $\Psi_L=\bigotimes_i\psi_{L(i)}$. Collect the permutation signals in the columns of $V$. With $d$ the Hamming distance, write
$$
G=V^*V,\quad G_{gh}=s^{d(g,h)},\quad Y=\sqrt G,\quad
p_f=VY^{-1}e_f,\quad a=Y_{ff}.
$$
The full word Gram matrix is a tensor power of $(1-s)I+s\mathbf 1\mathbf 1^T$. Its restriction gives $G\succeq(1-s)^n I$. The $p_f$ form an orthonormal basis of the signal span. Permuting the alphabet preserves $Y$ and acts transitively, so $a$ is constant.

Here is the [exchange estimate](GAP.md#the-exchange-test) in this setting. Fix $f$ and write $X_L=\langle\Psi_L,p_f\rangle$, real by the Gram formula. In particular $X_g=Y_{gf}$ for a permutation $g$. Let $D$ be the largest
$$
 |X_gX_L-X_hX_K|
$$
where $g,h$ are permutations and $(h,K)$ results from exchanging the letters of $(g,L)$ on two ports. Then
$$
 P_{\rm joint}=a^2,\qquad a^2-P\ge\frac{a\lambda_{\min}(Y)}8 D^2
 \ge\frac{(1-s)^n}{8}D^2. \tag{1}
$$

To verify this, choose local bases with real signal vectors using the positive square root of the local Gram matrix. Average the detector over alphabet permutations with the corresponding relabelling of guesses. These permutations act by local real orthogonal matrices. The averaged effects $M_g$ and their partial transposes $M_g^\Gamma$ on the fixed pair each form a covariant measurement of success $P$. The product signal projectors are unchanged by partial transposition.

For either measurement, let $E_g$ be its compression to the signal span in the $p$ basis. Put $Z_g=aY-Ye_ge_g^*Y$. Then
$$
 z^*Z_g z=a\min_c (z-ce_g)^*Y(z-ce_g)
 \ge a\lambda_{\min}(Y)\sum_{j\ne g}|z_j|^2.
$$
Completeness gives $a^2-P=m^{-1}\sum_g\operatorname{tr}(E_gZ_g)$. The same identity holds for any joint measurement, and projecting onto the $p_g$ with any completion off their span attains $a^2$.

By covariance and completeness, $\operatorname{tr} E_f=1$ and $1-(E_f)_{ff}\le(a^2-P)/(a\lambda_{\min}(Y))$. For either full effect $M=M_f,M_f^\Gamma$, using $M^2\preceq M$ gives
$$
 \sum_j\|(M-|p_f\rangle\langle p_f|)p_j\|^2
 \le 2(1-(E_f)_{ff}).
$$
Simultaneous position and alphabet permutations fixing $f$ can move any exchange to the fixed pair without changing its $X$ values. No port symmetry of the detector is needed. On that pair,
$\langle\Psi_g,M_f\Psi_L\rangle=\langle\Psi_h,M_f^\Gamma\Psi_K\rangle$
by reality of the input vectors. In each element the bra is a unit signal. Replacing both effects by $|p_f\rangle\langle p_f|$ and adding the two errors proves (1).

## Three possible overlaps

Identify positions with their labels under $f$, so $f$ is the identity. Take $L$ with $n-1$ copies of $x$ and one $y\ne x$ at position $j$. The overlap $X_L$ takes values $A,B,C$ according as $j=x$, $j=y$ or neither.

Indeed let $v_g=\langle\Psi_g,\Psi_L\rangle$. Its three values according to $g(j)=x,y$ or neither are $s^n,s^{n-2},s^{n-1}$. On functions of $g(j)$, $G$ acts by a matrix with constant diagonal and constant off-diagonal. In row $g$ the sum over $h(j)=b$ depends only on whether $b=g(j)$ by relabelling and permuting positions other than $j$. Each off-diagonal sum includes a transposition of two entries of $g$, contributing $s^2$.

Let $\lambda_0,\lambda_1$ be the eigenvalues on constants and on mean-zero functions of that letter. Thus $0<\lambda_1<\lambda_0\le m$ and $\lambda_0-\lambda_1\ge ns^2$. As $X_L=(Y^{-1}v)_f$,
$$
 (A,B,C)=\alpha(s^n,s^{n-2},s^{n-1})+\beta(1,1,1),\quad
 \alpha=\lambda_1^{-1/2},\quad
 \beta=(\lambda_0^{-1/2}-\alpha)\operatorname{mean}(v).
$$
In particular
$$
 -\beta\ge\frac{\lambda_0-\lambda_1}{2m^{3/2}}\frac{s^{n-2}}n
 \ge\frac{s^n}{2m^{3/2}}.
$$
Since $0<-\beta\le\alpha s^{n-2}$, all three absolute values are at most $\alpha s^{n-2}$. Their determinant satisfies
$$
 C^2-AB=\alpha(-\beta)s^{n-2}(1-s)^2>0. \tag{2}
$$

## Finding a useful permutation

Call the identity and the fixed-point-free involutions exceptional, and denote their set by $E$. For any transposition $\tau$, $E$ and $\tau E$ are disjoint. In fact $\tau$ itself has a fixed point. For a fixed-point-free involution $g$, if $\tau g$ is an involution then $g$ commutes with $\tau$. Hence $g$ swaps the two points moved by $\tau$, so $\tau g$ fixes both and cannot be the identity for $n\ge3$.

The columns of $Y$ at the identity and at $\tau$ have unit norm and inner product $s^2$. Their norms outside $E$ and $\tau E$, respectively, are the same number $r$ by alphabet symmetry. Split their inner product over $E$ and its complement. Each part is at most $r$ in absolute value by disjointness and Cauchy–Schwarz. Hence some $g\notin E$ satisfies
$$
 |X_g|\ge\frac{s^2}{2\sqrt m}.
$$

## Eliminate the other signal

Choose $i,j$ as follows. If $g$ fixes a position $i$, take any moved $j$. Otherwise take $i$ on a cycle of length at least three and $j=g(i)$. Put $x=g(i)$, $y=g(j)$ and let $h$ swap these entries of $g$.

* Test 1 uses mostly $x$ with one $y$ at $i$.
* Test 2 uses mostly $y$ with one $x$ at $j$.

Exchange both positions $i,j$ between $g$ and each test word. Each time the resulting signal is $h$ and the unique minority letter moves to the other position. The table gives the overlap of the test word before and after exchange.

| Choice | Test 1 | Test 2 |
|---|---|---|
| $g(i)=i$, $g(j)\ne j$ | $(A,C)$ | $(C,B)$ |
| $j=g(i)$ on a longer cycle | $(C,A)$ | $(B,C)$ |

Write the two pairs in one row as $(u_1,v_1)$ and $(u_2,v_2)$. Each gives $|X_g u_i-X_h v_i|\le D$. Multiply the differences by $v_2$ and $v_1$ respectively and subtract. The $X_h$ terms cancel. In either row (2) gives
$$
 |X_g|(C^2-AB)\le 2\alpha s^{n-2}D,\qquad
 D\ge\tfrac12 |X_g|(-\beta)(1-s)^2
 \ge\frac{s^{n+2}(1-s)^2}{8m^2}.
$$
Substituting into (1) proves the stated bound.

## One exact numerical comparison

For $n=3$, $s=1/2$ the Gram eigenvalues on constants, the permutation sign and their joint orthogonal complement are $2,1/2,7/8$ respectively. Use the identity signal and word $211$. Exchanging the first two positions gives signal $213$ and word $121$. Writing $t=Y_{213,123}$, direct evaluation on these three subspaces gives
$$
 tB-aA=\frac{21-5\sqrt7}{336},\qquad
 a\lambda_{\min}(Y)=\frac14+\frac{\sqrt7}{6}.
$$
Consequently (1) certifies
$$
 P_{\rm joint}-P\ge\frac{43\sqrt7-78}{774144}>\frac{46}{10^6}.
$$

Run **python3 -IBS full.py**. The [reader](full.py) checks the letter sums as integer polynomials, exhausts the exceptional-set test and both exchange cases for $3\le n\le8$, and moves each chosen pair to the first two ports. It verifies the three spectral projectors and the last bound by exact rational arithmetic in $1,\sqrt7$. The finite checks illustrate the proof for arbitrary $n$.
