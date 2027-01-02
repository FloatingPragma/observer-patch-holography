# How often must the relay answer when negative signs are rare?

**2a · [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) · Conditional theorem.** The [three-source separation](RARE.md) extends to **every number of sources n at least three**. For the family below we calculate the exact critical success probability at sufficiently small positive d and its limit for the complete table, including failure.

For three sources one finite preparation admits independent classical sources at success 0.2713228 and excludes them at 0.2713230. These are exact arithmetic comparisons, with a very rare report. The [28% example](RARE.md) has a much larger probability for that report.

[Exact construction and controls](rare_limit.py) · [Finite experiment design](BATCH.md) · [Full correlations](STAR.md) · [Lower guarantee for arbitrary complete tables](POSITIVE.md)

## One family of measurements

Use the [same trial convention](RARE.md#what-the-four-observers-record). Each outer laboratory i chooses a bit and measures one sign. The relay has no setting. Define an attempt before any filtering. The target erases the relay report independently, reporting failure with probability $1-\eta$. An independent classical competitor may select reports using all its source variables. Settings are independent of those variables. It must match all readings, failures included.

Each source sends one half of $\sqrt{1-d}|00\rangle+\sqrt d|11\rangle$ to each of its two recipients. Write x for the setting vector, a for the sign vector, and take

```math
1/3\le\alpha\le2/5,\qquad 0\le h\le\alpha^{n/2},\qquad 0<d<1/2,\qquad c=1-2\alpha d,\quad s=\sqrt{1-c^2}.
```

The measurement at i is $cZ+(-1)^{x_i}sX$. At the relay identify a subset Z of the n indices with its basis word (ones on Z). For each unordered complementary pair except the empty/full pair use the two projections on $(|Z\rangle\pm|\bar Z\rangle)/\sqrt2$. For the remaining two words, denoted 0 and 1, use the three effects

```math
R=(1-h^2)|1\rangle\langle1|,\qquad B_\pm=(|0\rangle\pm h|1\rangle)(\langle0|\pm h\langle1|)/2.
```

They sum to the identity on those two words. R is the rare individual report. At $h=0$ the other two reports split the empty label by a fair coin.

Let $C(d)$ be the largest success probability for which the complete table has an independent classical explanation. A largest rate exists by compactness of finite strategy probabilities and relay responses. Further independent erasure gives every smaller rate.

**Theorem.** Put $z=\alpha d$, $V=2\sqrt{d(1-d)}s$ and

```math
f=1-(1-h)/2^{n-1},\quad b=(1-h^2)^{1/n},\quad r=\sqrt\alpha f^{1/n},\quad t_{\ast}=\frac{1+\alpha}{b+2r}.
```

For sufficiently small positive d set

```math
A=f^{1/n}V/(2d),\quad B=b\big[(1-z)^{n-1}(1-(n+1)z)\big]^{1/n},\quad D=1+\alpha-2\alpha d,\quad t=\frac{D}{A+B}.
```

At each fixed $n,\alpha,h$ in this range the exact critical rate satisfies

```math
\boxed{C(d)=t^n\quad\text{for all sufficiently small positive }d,\qquad\lim_{d\downarrow0} C(d)=t_{\ast}^n.}
```

The [finite verification](rare_limit.py) also proves the formula directly at the parameters of [the first counterexample](RARE.md). There $n=3,\alpha=10/29,d=1/50,h=0$. The result is $0.27824127\lt C(d)\lt 0.27824128$. Splitting or joining the identical empty reports by a private coin does not affect feasibility.

In particular $t_{\ast}\lt 7/10\lt 1/\sqrt2$. At sufficiently small positive d the complete table therefore fails the proposed extension of [Theorem 4](STAR.md#quantum-sources) even at some rates strictly below $2^{-n/2}$. An ordinary shared-randomness model exists before any erasure. The full correlations still satisfy that theorem. This limit leaves open the best universal constant over all biased quantum tables and concerns networks with at least three sources.

At $n=3,\alpha=9/25,h=17/100$, the limit is between 0.27132290 and 0.27132291. For increasing n, the nth root of the limiting threshold tends to $(1+\alpha)/(1+2\sqrt\alpha)$. Its minimum on the displayed interval occurs at $\sqrt\alpha=(\sqrt5-1)/2$ and equals that same number. The limits are successive. No particular rate of decrease in d with n is asserted.

## What the laboratories can compare

Let S be the set of negative signs in a cell. The diagonal contribution from source word Z is

```math
D_Z(S)=d^{|Z|}(1-d)^{n-|Z|}(\alpha d)^{|S\triangle Z|}(1-\alpha d)^{n-|S\triangle Z|}.
```

Put $e=(V/4)^n$. At a complementary pair let $g=1$ for an ordinary pair and $g=h$ for the exceptional pair, always taking the empty word first there. On the two reports with sign $\sigma=\pm1$ the complete probabilities before erasure are

```math
P(a,Z\sigma\mid x)=\tfrac12(D_Z(S)+g^2 D_{\bar Z}(S))+\sigma g e\prod_i a_i(-1)^{x_i}.
```

Indeed the two words differ in every position, so their cross term uses all n off-diagonal matrix elements. The rare label contributes $(1-h^2)D_1(S)$. The outer table after summing the labels is the product of the individual laws. Each sign has mean $m=c(1-2d)$ at either setting.

For every S, $\sqrt{D_Z(S)D_{\bar Z}(S)}=e$. Thus we can deduct $g e$ from the diagonal of each sign label. Supply that uniform part and the cross term together by assigning weight $2g e$ to each tuple of alternating instructions $a_i=u_i(-1)^{x_i}$ with $\prod_i u_i=\sigma$. The remaining nonnegative cells are independent of the settings and could all be supplied by constant signs. This proves complete locality with shared randomness.

## An upper bound from observed probabilities

At an independent source let $p_i$ be the total probability of an alternating instruction and $q_i$ that of a constant negative instruction, after including any private randomness. The observed marginals impose $p_i+2q_i=1-m$. The all-alternating Walsh coefficient of the product of signs has summed absolute weight $\eta f V^n$ across the reports. Only an all-alternating tuple contributes. Therefore $\prod_i p_i\ge\eta f V^n$.

**Look at all negative answers with report R.** At the all-zero setting, every tuple yielding this event either has constant negative instructions everywhere or changes an answer at some site i. In the latter case it produces exactly one positive sign at i at the setting obtained by switching i alone. Sum the probabilities of these n single-positive cells with R and subtract from the all-negative cell with R. The instructions and report distribution are independent of the settings. The union bound therefore gives

```math
\prod_i q_i\ \ge\ \eta(1-h^2)d^n\big[(1-z)^n-nz(1-z)^{n-1}\big]=\eta(dB)^n.
```

This sharpens the earlier [rare-label inequality](RARE.md#an-inequality-for-independent-classical-sources) by using the complete sign string. Take nth roots, add twice the second bound to the first, and use the arithmetic mean bound at each step. This gives

```math
2d\eta^{1/n}(A+B)\ \le\ \frac1n\sum_i(p_i+2q_i)=1-m=2dD .
```

Thus $\eta\le t^n$. Simply discarding R because of its small probability would lose one of the two tests.

## Independent sources at the bound

Let $\eta=t^n$. At each laboratory independently take the four instructions with probabilities

```math
\Pr(--)=d B t,\qquad \Pr(+-)=\Pr(-+)=d A t,\qquad \Pr(++)=1-d(B+2A)t.
```

They have the measured mean. The relay can implement any joint weights of tuples and successful reports whose sum at each tuple is at most its product probability. Divide by that probability to choose the report and give the unused part to failure. The resulting failure cells are automatically correct by subtraction from the product outer law.

We construct the weights **before** multiplying by $\eta$. Two categories use exactly their available mass.

1. Each all-alternating tuple already used above requires $f(V/2)^n=(dA)^n$. For fixed first signs just one report per complementary pair uses the tuple. Multiplication by $\eta$ gives exactly its product probability.
2. For R, normalize by its mass $(1-h^2)d^n$. Put $(1-z)^{n-1}(1-(n+1)z)$ on the all-constant-negative tuple. For each site i put $z(1-z)^{n-1}$ on **each** of the two tuples alternating at i alone and otherwise constant negative. At every setting one orientation gives a single positive sign and the other contributes to the all-negative cell. Keep constant tuples at their original probabilities for every cell with at least two positives. This matches R. After restoring its mass and applying $\eta$, the all-constant-negative tuple is used exactly at its product probability.

### How to distribute the residual probabilities

For each pair write $W(S)=D_Z(S)+g^2D_{\bar Z}(S)-2g e$. Split any instructions representing W equally between the two signs of that report. The following steps are exact. Limits are used only to check positivity and available mass.

* On an ordinary pair distribute $W(S)$ between the two source words in proportion to $D_Z(S)$ and $D_{\bar Z}(S)$. For each word Z call its share $w_Z(S)$. If $Z\not\subseteq S$, use the constant sign tuple with negative set S for this share. Its weight is $O(d^{|S|+2})$, since $|Z|+|S\triangle Z|=|S|+2|Z\setminus S|$.
* For the remaining cells of Z fix negative instructions on $H=Z$ and use the other positions as a free set F. Denote by $w(J)$ the share for $S=H\cup J$, $J\subseteq F$.
* On the exceptional pair use W directly. Hold site one constant. When its sign is negative use H consisting of site one, otherwise use empty H. In both groups F consists of the other sites and $w(J)=W(H\cup J)$.

For each such group take, for every $K\subseteq F$, the tuple with constant negatives on H, alternating signs on K and constant positives elsewhere. Use all initial signs of the alternating instructions. Give **each** of those tuples weight

```math
y(K)=\sum_{K\subseteq J\subseteq F}(-1)^{|J|-|K|} w(J).
```

At any setting, for every $K\supseteq J$ exactly one choice of initial signs gives negative set $H\cup J$. Summing over those K gives $w(J)$ by inclusion-exclusion. These tuples never alternate at every site.

For $|H|+|J|\lt n$ we have

```math
w(J) = d^{|H|+|J|}\bigl(\gamma\alpha^{|J|}+o(1)\bigr),
```

where $\gamma$ is one except for the exceptional group with site one negative, where $\gamma=\alpha$. Indeed the subtracted term is $O(d^n)$. On an ordinary pair the selected word lies in S, so the relative subtraction tends to zero. On the exceptional pair the full word contributes only higher order here. For $|H|+|J|=n$ the leading coefficient is at most $\gamma\alpha^{|J|}$. For ordinary pairs this follows by subtraction. For the exceptional pair it follows from $(\alpha^{n/2}-h)^2\le\alpha^n$.

Thus in $y(K)$ the term $w(K)$ dominates all strict supersets when $|H|+|K|\lt n$. At size n there is no strict superset and the weight is nonnegative already. There are finitely many tuples, so the entire construction is nonnegative for sufficiently small d.

### Why no tuple is overspent

Write $j=|H|$, $k=|K|$. Divide its product probability by $d^{j+k}$. The limit is $t_{\ast}^{j+k} b^j(2r)^k$. Constant tuples from the higher-order cells above contribute zero in this normalization. The same holds for R outside the all-negative tuple, since each of its other weights is $O(d^{n+1})$. The higher-order cells cannot require a constant tuple with all negative signs, because every Z is included in the full S. In the grouped construction H is always proper. Thus neither of the two saturated categories receives any additional weight.

For every remaining tuple, at most one ordinary word supplies its leading weight, since H specifies that word. The exceptional group adds at most $\alpha^{k+1}$ if H consists of site one. For empty H only the exceptional group contributes. The total leading coefficient before erasure is at most $(1+\alpha)\alpha^k$. We have

```math
b^n\ge1-(2/5)^3,\quad f\ge3/4,\quad t_{\ast}\le\frac{7/5}{(1-(2/5)^3)^{1/3}+2(3/4)^{1/3}/\sqrt3}<7/10,\quad \alpha/r\le\sqrt{2/5}/(3/4)^{1/3}<7/10 .
```

Using $r$ in place of $2r$ only weakens the estimate. The limiting ratio of required to available mass is therefore at most

```math
(1+\alpha)b^{-j}t_{\ast}^{n-j-k}(\alpha/r)^k .
```

For $j\le n-2$ this is at most $(7/5)(7/10)^2/(1-(2/5)^3)\lt 1$. For $j=n-1$ there is no exceptional contribution because $n\ge3$, so drop the factor $1+\alpha$ to get a bound of $(7/10)/(1-(2/5)^3)\lt 1$. All other tuples have strict slack for sufficiently small d. This proves feasibility at the bound and completes the proof.

## Finite checks and scope

Run **python3 -IBS rare_limit.py** here. For the three-source example with $h=17/100$ take $\alpha=9/25$, $u=1-10^{-10}$ and $d=(1-u^2)/(1-\alpha u^2)$. This makes $V=4d\sqrt{\alpha}u(1-\alpha d)$ rational. The replay also uses the same d and $\alpha$ at three sources with $h=0$ and four sources with $h=1/16$, then checks the larger d of the first counterexample separately.

The reader divides each product probability by $t^n$ and compares it with the joint weights before erasure. Each factor after division is $dB$, $dA$, or $(1/D-d)B+(1/D-2d)A$. The coefficients are positive on the tested inputs. The reader bounds the roots by rationals, verifies the two exact equalities by their nth powers and checks every remaining tuple with lower bounds on its supply. For a direct simulation just below the critical rate it takes lower rational bounds on A and B, obtained from dyadic brackets for $f^{1/n}$ and B by 60 bisections of $[0,2]$, normalizes by their sum to give the exact marginals and compares every setting, sign and relay label, including failure.

The sources, instruments and independent erasure are supplied. These results do not establish their operation in the repair law or certify a physical violation from a finite experimental sample.
