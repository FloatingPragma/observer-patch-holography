# How much can six signs carry?

**Janus Scatter · 2a · Observer measurements.** Three neighbours can each receive a bit that the author has read. Any two of the six fresh second signs together reveal nothing about the three bits. Six signs are necessary for this guarantee. The construction uses the public second sign already present in a [Janus Turn page](../janus_turn/PLAN.md). The final law remains open.

[Experiment plan](PLAN.md) · [Local rule and receiver](law.py) · [Exhaustive checks](test_capacity.py)

## Why the directions alone cannot do this

Suppose the joint law of a reader's record depends on each incoming direction $p_i$ affinely, with the other inputs fixed. Thus two lotteries with the same mean give the same record distribution. This [equivalence of preparations](../janus/split_reader/AFFINE.md) must hold for the reader's **whole** record.

An exactly decoded Boolean label would have an affine mean taking values in $\{-1,1\}$ on each twelve-port slice. If nonconstant on a slice, its values at opposite ports must sum to zero. Indeed their midpoint is common to all opposite pairs, and a sum of $2$ or $-2$ would force constancy. The affine map on that slice is then linear.

The five neighbours of a port $g$ average to $g/\sqrt5$ by rotation and their common projection onto $g$. Their five Boolean values would have to sum to $\sqrt5$ times the value at $g$, impossible for integers. Each slice is constant, so changing one input at a time leaves the label unchanged. This rules out even the product of the three signs of $g_i\cdot p_i$ for fixed port axes $g_i$. It also rules out any larger exact label by testing one value at a time.

## What the neighbours can read instead

Let $u_i$ be the incoming classical sign on contact $i$. At the opening it is the independently drawn second sign $y$ of a page with verdict $w=xy$ and request $q$. Holding $wq$ fixed still allows either $y$. Later the listener recovers its incoming bit from the preceding received word. This distinguishes preparations beyond the directions.

Index contacts modulo three. Let $\nu=\operatorname{sign}(\sum_i u_i)$ and $v_k=u_{k-\nu}$. The sum is unchanged, so the receiver of the full triple can invert the permutation. Use the actual route $\delta$ and write $a_i,b_i$ for the second signs on the two fresh pages of comparison $i$. Draw the three $a_i$ independently and fairly. Set

$$
b_i=v_{i-\delta}a_{i+1}a_{i+2}.
$$

Contact $k$ can recover $v_k$ from the received word by multiplying $b_{k+\delta}$ by the two $a$ signs at the other indices. The product of the three $b$ signs also equals the product of the incoming bits. Each pair of the six signs is independent and fair, since its two products use distinct nonempty subsets of the three fair draws. Setting $x=wy$ preserves each verdict.

## The exact bound

Fix the directions, requests, verdicts and current route as public side information. Require the same uniform law on every one or two fresh second signs **for each label**. Compare labels available at the same side information. A route can itself reveal a product of signs at a tie. Later decisions can disclose more. Averaging over labels before imposing the condition would allow all 64 words to encode distinct equally likely labels.

For a fixed label let $Y$ be the six signs. The constant and the six coordinates are orthonormal in expectation. For any proposed word $z$,

$$
\mathbb E(1+z\cdot Y)^2=7.
$$

The squared integer is 49 on $z$ and at least one everywhere since $z\cdot Y$ is even. Hence $\Pr(Y=z)\le1/8$. Distinguishable labels need disjoint supports. At most eight fit. At eight labels they partition the 64 words into uniform sets of eight. Each conditional entropy is then exactly three bits, the lower bound even for a single label. Compared with six independent signs the conditional entropy falls by three bits. With uniform labels the mixture remains uniform.

With $n<6$ signs, orthogonality alone needs at least $n+1$ words per label and $8(n+1)>2^n$. Thus six is the minimum for eight labels, and reading any nonconstant bit requires at least three signs under the stated condition. The rule meets both bounds for either fixed route. Three fair draws suffice. This capacity counts distinguishable public records, with no claim about particle identity or the dimension of an affine state.

## How much choice remains?

Keep the independent $a$ triple and require $b_i=v_{i-\delta}f(a_i,a_{i+1},a_{i+2})$ with the same sign function at every index. Fairness and independence from each $a_j$ remove the constant and single-sign terms in the expansion of $f$ in products of signs. Only the three pair products and the triple product remain. In $f^2=1$ the six cross terms have six distinct nonconstant products, so at most one coefficient survives. It is $+1$ or $-1$. The triple product would make all three masks identical, violating pair independence. Each of the three pair choices works. Excluding $a_i$ from its own mask leaves the displayed rule up to a common sign. Preserving the product of the incoming bits fixes that sign too.
