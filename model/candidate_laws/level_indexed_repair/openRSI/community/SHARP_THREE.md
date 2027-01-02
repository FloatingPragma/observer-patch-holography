# The sharp universal rate for three classical sources

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Each of three wings records a bit at one of two settings. The relay has no setting and finitely many reports. Assign identifiers before any selection and choose settings independently of each other and the sources. Assume the complete table before erasure admits a shared-randomness explanation. When the relay is ignored the three recorded answers must be independent at every setting triple.

An independent coin erases the relay's report with probability $1-\eta$. Keep the answers on every trial with a separate failure label. A competing classical model can choose its three independent source distributions for this target. Each source is shared by one wing and the relay. The wings have access only to their own source, setting and private coins. The relay can use all three sources and private coins to select reports and failures.

**The largest success rate guaranteed for all such tables is**

```math
\boxed{\eta=\alpha^2=\frac{7-3\sqrt5}{2}=0.145898\ldots,\qquad
\alpha=\frac{3-\sqrt5}{2},\quad \beta=1-\alpha,\quad \beta^2=\alpha .}
```

The proof gives the complete probabilities, including failures. A further independent erasure gives all smaller rates. [Biased examples](BIASED_MASKS.md) exclude every larger universal guarantee. The lower guarantee also applies to any independent quantum preparation admitting shared randomness for the complete table. Sharpness in the independent quantum class remains open.

[Two wings](THIRD.md) · [Four or more](FOUR_MASKS.md) · [Integer certificate](sharp_three.py)

## Reduction to three choices of prior

Fix a shared-randomness explanation. A list gives one potential answer for each setting. Include the local coins in these lists. For a tuple s of three lists let $\mu(s)$ be its probability summed over the relay's reports. As in [the two-wing proof](THIRD.md#the-product-bound-on-lists), it suffices to find priors $Q_i$ with the observed one-wing marginals such that

```math
P(s):=\prod_i Q_i(s_i)\ge \eta\mu(s).
```

At each tuple of positive product mass the relay reports each label with probability equal to its original joint weight with the tuple times $\eta/P(s)$. The remainder gives failure. The product priors have exactly the unfiltered outer law, so subtraction gives the target independent erasure in each failure cell as well. Zero product mass requires no action.

The four lists at each wing fall into two classes, constant and changing. Lists in opposite classes agree in exactly one reading. The two lists of the same class disagree at both settings. For list j at wing i write $U_i(j)$ for the smaller probability of its two prescribed answers. Selecting all three minimizing settings gives $\mu(s)\le\prod_i U_i(s_i)$.

The priors giving the two measured marginals form a line segment. Let $p_i$ be its width in any one entry. In fact, if the two negative rates are a and b, the always-negative probability ranges from $\max(0,a+b-1)$ to $\min(a,b)$. This gives $p_i=\min(a,b,1-a,1-b)$. Parametrize the segment by

```math
Q_i(j)=p_i r_i(j)+e_i(j),\qquad
U_i(j)=p_i+e_i(j).
```

Here $r_i(j)$ is the same fraction r on both lists of one class and $1-r$ on the other class. The offsets $e_i(j)$ are the minimum list probabilities and are nonnegative. At most one offset is positive within each class, since at the endpoint minimizing a class at least one of its two entries vanishes. If a width is zero, take midpoint priors everywhere. They dominate the U values with factor one on that wing and at least one half on each other wing. This gives at least $1/4$, even with zero entries.

Assume positive widths. Restrict the three free fractions to $[\alpha,\beta]$. Within this cube minimize $\max_s \mu(s)/P(s)$ and suppose the minimum exceeds $1/\eta$. The maximum is continuous with positive denominators. Call maximizing tuples active. Put $q_i(j)=Q_i(j)/U_i(j)\ge r_i(j)$. Every active tuple satisfies

```math
P(s)<\eta\mu(s),\qquad \prod_i q_i(s_i)<\eta .
```

If some other choice in the cube gives $P(s)\ge\eta\mu(s)$ on every active tuple, moving slightly toward that choice improves all active products by concavity of $\log P(s)$. All inactive ratios remain below the old maximum by continuity. This contradicts minimality.

## The possible class words

Encode the three classes of a tuple by a three-bit word. A word and its bitwise complement cannot both be active. To prove this, take two such tuples. At each wing they have one common reading, which selects precisely their two lists. Let $X_i$ be the first list's share of that reading under the prior. Then $X_i\le q_i$ for that list and $1-X_i$ is bounded in the same way for the second. Independence of the three common readings and the two strict product inequalities give

```math
X_1X_2X_3+(1-X_1)(1-X_2)(1-X_3)<\eta .
```

Swap tuples and reorder wings so $X_1\ge X_2\ge1/2$. Write $b=X_2$. The first active tuple gives $X_1 b\lt \eta/\alpha=\alpha$, hence $b\lt \beta$. The second gives $(1-b)(1-X_3)\lt \alpha$. The sum on the left therefore satisfies

```math
\begin{aligned} X_1 b-(1-X_3)(X_1+b-1) &\ge X_1 b-\frac{\alpha}{1-b}(X_1+b-1)\\ &\ge 2\alpha-\frac{\alpha^2}{b(1-b)} \ge 2\alpha-\frac{\alpha^2}{\alpha\beta}=\eta . \end{aligned}
```

Indeed the middle expression decreases with $X_1$ because $b(1-b)\lt \alpha$, so substitute its upper bound $\alpha/b$. This contradicts the strict inequality.

If all active words agree at one coordinate, give that class fraction $\beta$ and both other wings midpoint priors. Every active product then covers $\beta/4\gt \eta$ of its U product. If all active words are within one bit flip of a common word, favor its three classes at $\beta$ each. The covered fraction is at least $\beta^2\alpha=\eta$. Either choice contradicts minimality.

The [eight-word check](sharp_three.py) enumerates all 256 subsets. The only sets left are the four words of even parity and the four words of odd parity. Select one active tuple of each class word. Any two agree in class on exactly one wing.

## On that wing the two lists must be different

Suppose instead the two tuples have the same list at their common-class wing. Write r for the fraction of its class. At that wing select the setting attaining its U value. Use the common reading on each other wing, and let $X,Y$ be the shares there for the first tuple. Dividing their two active products by the independent probability of these readings gives

```math
XY+(1-X)(1-Y)<H=\eta/r\le\alpha<1/2 .
```

The two shares must lie on opposite sides of one half. Put $X\gt 1/2\gt Y$ by ordering the wings. On these two wings write $a,1-b$ for the first tuple's class fractions, so the second uses $1-a,b$. The other two active words include one with fractions $a,b$ here and $1-r$ on the original wing. The three constraints imply

```math
X(1-b)<H,\qquad (1-Y)(1-a)<H,\qquad ab<\eta/(1-r).
```

Put $d=1-2H\gt 0$. The small sum above implies $(2X-1)(1-2Y)\gt d$. The first two inequalities bound this product above by $(b-d)(a-d)/[(1-b)(1-a)]$ with both numerator factors positive. Expanding gives $ab\gt d$. But $\eta(2/r+1/(1-r))\le1$ by convexity on $[\alpha,\beta]$ and checking the endpoints, so $\eta/(1-r)\le d$. This contradiction proves the assertion.

## Four mutually incompatible tuples

Each wing now uses its four lists once among the four selected tuples. Number those tuples from 0 to 3 and independently label the lists at each wing by the tuple in which they occur. The selected tuples are the four diagonal entries $(j,j,j)$.

For the numbering first choose a tuple whose class fractions are all at most $1/2$ or all at least $1/2$. One exists because the all-preferred word and its complement have opposite parity. Call it tuple 0 and call its classes zero. The class words are now the even words. Put $x_i=r_i(0)$ and $u_{ij}=e_i(j)/p_i$. At most one of the $u_{i0}$ can exceed $31/50$. Otherwise the product of q on tuple 0 would exceed

```math
\alpha\left(\frac{\alpha+31/50}{1+31/50}\right)^2>\eta .
```

Number the wings from zero with that possible exception first. Order the remaining two so that $x_1\le x_2$. Order the remaining tuples so the class words in order are 0, 3, 6, 5 in binary, least significant bit on wing zero. Write $r_{ij}$ for $x_i$ or $1-x_i$ according to this bit. The prior vector on wing i, in units of $p_i$, has entries $v_{ij}=r_{ij}+u_{ij}$.

A function W on the 64 list tuples is determined in expectation by the measured outer probabilities if on each coordinate line the sum of its two entries of class zero equals the sum of its two entries of class one. Indeed on one wing that relation cuts out the three-dimensional span of the constant function and the two individual answer bits. On three wings applying the condition along every line leaves the tensor product of those spans, as is seen by completing each basis by a fourth function. Every product in that span can be measured with at most one setting per wing. In particular $E_\mu W=E_P W$ by unfiltered independence.

The reader supplies fourteen nonnegative functions W satisfying these line tests. Divide each array by its first entry, giving value one at all four diagonal entries. It suffices to show that **one** of the functions satisfies

```math
\mathcal D(W)=\sum_{j,k,l}\big(\mathbf 1_{j=k=l}-\eta W(j,k,l)\big)v_{0j}v_{1k}v_{2l}\ge0 .
```

Indeed multiplication by $\prod_i p_i$ then gives $P(\text{diagonal})\ge\eta E_P W=\eta E_\mu W\ge\eta\mu(\text{diagonal})$, contrary to strict activity of every diagonal entry.

## The potentially unbounded offset

When $x_i\le1/2$ throughout, the offset $u_{00}$ can be arbitrarily large in the necessary tests used below. For $u_{00}\ge3/2$ we prove that it suffices to check the constant term of $\mathcal D$ as a function of that offset.

First $u_{10},u_{20}\lt 51/200$. Indeed activity of tuple zero implies for $i=1,2$

```math
\alpha\frac{\alpha+u_{00}}{1+u_{00}}\frac{\alpha+u_{i0}}{1+u_{i0}}<\alpha^2,
\qquad u_{00}u_{i0}<\alpha .
```

At wing two, lists 2 and 3 are in the same class. Choose $J\in\lbrace 2,3\rbrace$ with $u_{2J}=0$. Use the penultimate function for $J=2$ and the last for $J=3$. The reader verifies that their slice $W(0,k,l)$ is the indicator of $k\in\lbrace 0,1\rbrace$ and $l\in\lbrace 0,J\rbrace$. Thus the coefficient of $u_{00}$ in $\mathcal D$ is

```math
(x_1+u_{10})(x_2+u_{20})-\eta(1+u_{10}+u_{11})(1+u_{20}).
```

It is nonnegative provided $\eta(1+u_{11})\le x_1x_2$, by expansion and $x_2\gt \eta$.

To prove that last inequality use activity of tuple 1. Writing $D=(1-x_0)x_2$, we have

```math
D\frac{1-x_1+u_{11}}{1+u_{11}}<\eta,
\qquad (D-\eta)(1+u_{11})< D x_1 .
```

Here $D\ge\alpha/2\gt \eta$. It suffices that $\eta D\le x_2(D-\eta)$, equivalently $(x_2-\eta)(1-x_0)\ge\eta$. Activity of tuple 2 and $x_1\le x_2$ give $x_0(1-x_2)^2\le x_0(1-x_1)(1-x_2)\lt \eta$. Finally on $\alpha\le x\le1/2$,

```math
(x-\eta)\left(1-\frac{\eta}{(1-x)^2}\right)\ge\eta .
```

The left side is concave since $(x-\eta)/(1-x)^2$ is convex there. It equals $\eta$ at $\alpha$ and exceeds it at $1/2$. Applying this at $x_2$ proves the coefficient claim.

## Exact finite certificate

Run **python3 -IBS sharp_three.py**. The reader checks all array signs, diagonals, line sums and the two special slices. In each string the four blocks fix the first coordinate, the four rows per block the second, and the digits the third. The only role of these supplied arrays is to prove inequalities. There is no numerical optimization in the verification.

Use the rational bounds $0.3819\lt \alpha\lt 0.381967$ and $\eta\lt E=0.1459$. The certificate uses E instead of $\eta$ on bounded boxes and for the constant term above. This only strengthens the test since $W\ge0$. The unbounded coefficient uses the exact $\eta$.

1. Start with $[0.3819,1/2]^3$ and $[1/2,0.6181]^3$. Discard boxes with $x_1\gt x_2$ throughout. On a box write $l_{ij}$ for the lower bound on $r_{ij}$ and $b_j=\prod_i l_{ij}$. If any $b_j\ge E$ discard the box since tuple j cannot be active.
2. Otherwise $q_i(j)=(r_{ij}+u_{ij})/(1+u_{ij})$ and diagonal activity give the following cap whenever the denominator is positive.

```math
0\le u_{ij}\le\frac{E-b_j}{b_j/l_{ij}-E}.
```

Also use the $31/50$ caps on $u_{10},u_{20}$. In the lower cube, if $u_{00}$ has no finite cap or its cap reaches $3/2$, split the comparison at $3/2$. Subdivide a box still lacking a required cap.

3. For the ordinary bounded case use the first twelve functions. At each wing take either endpoint of its x interval. In each class take both offsets zero or put one of the two offsets at its cap with the other zero. These $2\cdot3\cdot3=18$ vectors have every admissible prior vector in their convex hull. The expression is multilinear in the three vectors. For a given W check all $18^3$ corner triples by clearing positive denominators. One W passing throughout certifies this case.
4. Where the large-offset case is needed, also check both choices of J with their respective special functions. Set $u_{00}=0$ to check the constant term, set $u_{2J}=0$ and use the additional $51/200$ caps on $u_{10},u_{20}$. The same corner test suffices. The coefficient proof restores all values $u_{00}\ge3/2$.
5. Whenever a required test fails to certify a box, bisect each coordinate and test the eight children. Endpoints are integers in units of $1/320000$. The reader requires every split to be exact and fails if further subdivision would be needed below this grid.

The replay visits 618 boxes, splitting 77. Ordering excludes 114 and activity excludes 243. The ordinary case alone covers 100. Both cases are checked on the remaining 84. This contradiction completes the lower bound. It concerns complete probabilities under the stated hypotheses. No detection efficiency, sample size or physical source on the repair law has been measured here.
