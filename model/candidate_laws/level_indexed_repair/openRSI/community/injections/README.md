# Guessing a sequence drawn without replacement

**2a · Proposed answer to [Physics Commons PC-91725](https://github.com/OpenRSI-Foundation/physics-commons/issues/17990).** Yes. At every fixed triple in the question, even the best separable measurement has strictly smaller success probability than the optimal joint measurement. This bounds the supremum over protocols with arbitrarily many rounds of local operations and classical communication (LOCC).

The distinction is visible in the whole list of answers. A joint detector can exploit the promise of distinct labels. A local detector must still define one complete measurement on its input ports, including when someone breaks the promise. At full sequence length a test input with just two different labels forces two inconsistent predictions for that same measurement.

The problem was posed by Xiaotian Li after [Murshid, Gupta, Russo and Bandyopadhyay, Theorem 1 and Conjecture 14](https://arxiv.org/abs/2506.20560). They establish the three-label, two-party case. [Murshid, Gupta and Bandyopadhyay](https://arxiv.org/abs/2612.40653) obtain the optimum for the separate task of unambiguous identification at positive overlap. Here every trial requires a guess. The quantum preparations, probability rule and available measurements are supplied by the problem. The proof gives no microscopic realization on the repair law.

## What an optimal detector has to do

Take $n\ge3$, $2\le k\le n$ and $0<s<1$. The $n$ individual unit vectors $\psi_i$ have overlap $s$ for distinct labels. Their Gram matrix $(1-s)I+s\mathbf1\mathbf1^T$ is positive definite, so they are a basis. For every word $w$ of length $k$ let $\Psi_w=\bigotimes_i\psi_{w(i)}$. These words form a basis of the full tensor product. Only the injections $f$ are sent, each with probability $1/m$ for $m=n!/(n-k)!$. Let $V$ have their $m$ vectors as columns. For Hamming distance $d$, define

$$
G=V^*V,\qquad G_{fg}=s^{d(f,g)},\qquad
Y=G^{1/2},\qquad p_f=VY^{-1}e_f .
$$

The positive square root $Y$ is real symmetric. The $p_f$ are orthonormal in the signal span $\mathcal H$, with $\langle\Psi_g,p_f\rangle=Y_{gf}$. Independent permutations of positions and of the alphabet preserve $G$, hence also $Y$ and its inverse. They act transitively on the injections. Thus $Y_{ff}=a=\operatorname{tr}(Y)/m>0$ for all $f$. The same permutations act unitarily on the full product space and carry $p_f$ to the correspondingly relabelled vector.

Write a measurement compressed to $\mathcal H$ as effects $E_f$ in the $p$ basis. For every $f$,

$$
Z_f=aY-Ye_fe_f^*Y\succeq0,\qquad \ker Z_f=\operatorname{span}\{e_f\}.
$$

Indeed conjugation by $Y^{-1/2}$ gives $aI$ minus the outer product of a vector of squared norm $a$. The success probability is
$$
\frac1m\sum_f\operatorname{tr}(E_fYe_fe_f^*Y)
=a^2-\frac1m\sum_f\operatorname{tr}(E_fZ_f).
$$
The projectors onto the $p_f$ attain $a^2$ after any completion on the orthogonal complement. Equality requires every $E_f$ supported on $e_f$, since each trace is nonnegative and zero trace implies $Z_f^{1/2}E_f^{1/2}=0$. Completeness fixes $E_f=e_fe_f^*$. Thus the optimal compressed measurement is unique.

## A constraint from the complete detector

Assume a separable measurement $(M_f)$ attains this value on the full input space. Let $P$ project onto $\mathcal H$. Then $PM_fP=|p_f\rangle\langle p_f|$ and $M_fp_f=p_f$ because $0\le M_f\le I$ and its expectation on $p_f$ is one.

Write $M_f=\sum_j |v_j\rangle\langle v_j|$ with product vectors, incorporating weights. Positivity and the rank-one compression imply $Pv_j=c_jp_f$ and $\sum_j|c_j|^2=1$. For $c_j\ne0$ set $w_j=v_j/c_j$. Applying $M_f$ to $p_f$ gives the stronger condition
$$
Pw_j=p_f,\qquad p_f=\sum_{j:c_j\ne0}|c_j|^2w_j. \tag{1}
$$
A product extension of the compressed vector by itself would be insufficient. Equation (1) also fixes their average on inputs with repeated labels.

For any such product $w=\bigotimes_i w_i$ put
$$
z_{i,b}=\frac{\langle\psi_b,w_i\rangle}{\langle\psi_{f(i)},w_i\rangle}.
$$
The denominators are nonzero because their product is $a$. For every injection $g$,
$$
\prod_i z_{i,g(i)}=Y_{gf}/a . \tag{2}
$$
For a general word $L$ the same product equals $\langle\Psi_L,w\rangle/a$.

## When a spare label exists

Suppose $k<n$. For each $f$ some $g$ with different image has $Y_{gf}\ne0$. Otherwise by transitivity $Y$ would be block diagonal by image, whereas $Y^2=G$ is strictly positive entrywise. Simultaneously permute positions and their labels under $f$, and independently permute the unused labels. This fixes $f$ and can move the occurrence of an unused label to any position and any unused label. Consequently (2) forces $z_{i,b}\ne0$ for every unused $b$ at every position $i$.

Replacing $f(i)$ alone by $b$ now determines that ratio from (2). To determine $z_{i,f(j)}$ for $j\ne i$, replace $f(j)$ by $b$ and $f(i)$ by $f(j)$ in the same injection. Divide its right side in (2) by the known nonzero $z_{j,b}$. All ratios are fixed, so every normalized extension $w$ has identical overlaps with the full word basis. Equation (1) makes $p_f$ itself a product.

In the individual $\psi$ bases the supports of the factors of this product are disjoint. Otherwise a repeated-label word has a nonzero expansion coefficient, impossible in $\mathcal H$. Each support contains its own $f(i)$ because the coefficient of $\Psi_f$ in $p_f$ is $(Y^{-1})_{ff}>0$. No unused label can occur either. By the same symmetry fixing $f$, its presence at one position forces its presence at each other position, violating disjointness since $k\ge2$. This would make every $p_f$ proportional to $\Psi_f$, contrary to orthogonality.

## When every label is used

Now $k=n$. Identify label $f(j)$ with position $j$ temporarily and abbreviate $z_{i,f(j)}$ to $z_{ij}$. Every column of $Y$ has a nonzero off-diagonal entry by transitivity and $Y^2=G$. The symmetry fixing $f$ moves any ordered pair of distinct positions to any other. Thus all $z_{ij}$ are nonzero by (2).

On a transposition and on a three-cycle relative to $f$, equation (2) gives real constants $t,b$ independent of the distinct positions and of the extension,
$$
z_{ij}z_{ji}=t,\qquad z_{ij}z_{j\ell}z_{\ell i}=b .
$$
Both orientations of the cycle have the same value. Multiplying them gives $b^2=t^3$, so $t>0$. Set $r=b/t$, a nonzero real number with $r^2=t$, $r^3=b$. The constants are common to all $f$ by relabelling. With $h_1=1$ and $h_j=z_{1j}/r$ for $j\ne1$, the two identities imply $z_{ij}=r h_j/h_i$ whenever $i\ne j$. In particular
$$
Y_{gf}=a r^{d(f,g)}
$$
because the $h$ factors cancel on permutations.

For a repeated-label word $L$, the extra factor in $\langle\Psi_L,w\rangle/a$ is $\prod_i h_{f^{-1}(L(i))}/h_i$. For fixed $f,w$ it depends only on the multiset $D$ of labels of $L$. Averaging by (1) shows
$$
\langle\Psi_L,p_f\rangle=a r^{d(f,L)}B_D . \tag{3}
$$
Initially the factor may also depend on $f$. A permutation of positions carries any $f$ to any other, while preserving $D$, Hamming distance and the inner product with the correspondingly permuted $p_f$. This removes that dependence.

Choose $L$ to contain $n-1$ copies of $x$ and a single $y\ne x$ at position $j$. Because $n\ge3$, choose a third label $z$. For $q=s,r$ write $u_q(f)=q^{d(f,L)}$. Its three values are
$$
\begin{array}{c|ccc}
f(j)&x&y&z\\ \hline
u_q(f)&q^n&q^{n-2}&q^{n-1}.
\end{array}
$$
Every other label gives the third value. Take the inner product of $\Psi_L$ with $\Psi_g=\sum_f p_f Y_{fg}$. Equation (3) and symmetry of $Y$ give

$$
u_s(g)=\langle\Psi_L,\Psi_g\rangle=aB_D\sum_f Y_{gf}u_r(f).
$$

On functions of $f(j)$, $Y$ acts by a matrix with constant diagonal and constant off-diagonal. Indeed $\sum_{f:f(j)=b} Y_{gf}$ depends only on whether $g(j)=b$, as follows. Take pairs $(g,b),(g',b')$ with the same equality status. Choose a position permutation $\pi$ fixing $j$ and taking $g^{-1}(b)$ to $(g')^{-1}(b')$. Then the alphabet permutation $\tau=g'\pi g^{-1}$ sends $b$ to $b'$. The map $f\mapsto\tau f\pi^{-1}$ transports the summation set, takes $g$ to $g'$ and preserves $Y$. It follows that all differences of entries of the three-value table for $u_s$ are a common multiple of the corresponding differences for $u_r$. But for both tables,
$$
u_q(z)-u_q(x)=q\,[u_q(y)-u_q(z)]
$$
where the arguments denote the labels at $j$. The bracket for $s$ is nonzero, so $r=s$. This gives $Y=aG$. Squaring and using invertibility forces $G=a^{-2}I$, impossible for $s>0$.

## The strict gap

Separable measurements with these finitely many guesses form a compact set. Each nonzero separable effect divided by its trace is in the compact convex hull of unit product projectors, so admits a finite decomposition. The traces are bounded and completeness is closed. Thus their maximum exists and the two contradictions put it strictly below $a^2$.

For completeness, each party can prepare a local maximally entangled pair of dimension $n$ and put one half into the detector. The other half stays in that party's laboratory. This preparation is product across laboratories. Local operations and messages preserve separability across laboratories, including upon conditioning on a guess and mixing its possible transcripts. With no prior shared entanglement the unnormalized state of the reserved halves for guess $f$ is therefore separable. Expanding the pairs in the defining bases gives this state as $M_f^T/n^k$. Full transposition preserves separability, so each $M_f$ is separable. Consequently

$$
P_{\rm local}\ \le\ \max_{\rm separable}P\ <\ P_{\rm joint}
=\left(\frac{\operatorname{tr}\sqrt{G}}{m}\right)^2.
$$

This argument allows any number of finite rounds and takes their supremum. There is no assertion of a uniform gap as $s$ tends to zero or one.

## How much success is lost?

[A second proof by exchanging local inputs](GAP.md) gives an explicit positive bound for each allowed triple. For three labels at overlap one half the certified losses exceed 0.00006 at length two and 0.000008 at length three. These are conservative lower bounds.

## Finite checks

OpenAI Codex agents developed and reviewed this proposed proof. It has no external adjudication here.

Run `python3 -IBS check.py`. The [checks](check.py) recover the local factors using a spare label and verify the repeated-label comparison by counting permutation distances with integer coefficients. They illustrate the proof, which treats all admissible sizes and overlaps.
