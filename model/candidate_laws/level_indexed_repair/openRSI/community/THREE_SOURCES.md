# How close can three independent sources come to the parity bound?

**2a · [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) · Conditional theorem.** In the [three-source experiment](PARITY.md) the largest universally safe relay success rate for independent classical simulation lies in

```math
\boxed{4/9\ \le\ \eta_{\ast}\ <\ 0.447051.}
```

The gap is under **0.261 percentage points**. Below or at the lower endpoint, every quantum target in the class has an independent classical account of the stated readings. A finite quantum example puts the upper endpoint out of reach. Determining the exact constant within the gap remains open.

[Exact comparisons and full tables](three_sources.py) · [Criterion for independent sources](STAR.md#the-criterion) · [Opposite parities](PARITY.md)

## The measurements and the claim

Each of three independent quantum sources feeds one outer laboratory and a common relay. Each outer laboratory chooses one of two settings and records one sign. The relay has no setting. Keep **every** attempt and all relay labels, including failure. The target replaces the relay label by failure independently with probability $1-\eta$. The competing classical account may select its reports using all three independent source variables. No independence of the selected subsample is presumed.

Use the label frequencies and label-weighted products of all three signs at every setting. As in [the definitions](PARITY.md), require the pre-erasure full correlations to admit a shared-randomness model, condition (b), and require the product averaged over labels to vanish for each setting, $M=0$. For these full correlations the bound above holds. It also holds for **complete tables** when, given each label and setting, every nonempty proper subproduct of signs has zero mean. The upper example has that property. For general biased lower moments there is no complete-table claim here.

## Why the lower bound covers both parities

Let $L(t)$ be the sum over labels of absolute Walsh coefficients at bit triple t. Use natural logs. For a distribution $\nu$ supported where $L\gt 0$ put

```math
J=\sum_{i=1}^3 H(\nu_i),\qquad F=J+\sum_t \nu(t)\log L(t),\qquad B=\log(9/4).
```

By [product optimization](STAR.md#a-relay-that-fails) we need $F\le B$ for every such distribution. The case $L=0$ is automatic. Write h for binary entropy and p for the smaller parity mass. The [two entropy estimates](PARITY.md#why-three-sources-improve-the-bound) give

```math
F\le\min\lbrace J-H(\nu),\ (J-h(p))/2\rbrace .
```

The first uses (b). The second uses anticommutation at opposite parities and source independence. In fact this minimum is at most B for **every distribution on the cube**.

For $p=0$ use the [single-parity calculation](PARITY.md#the-sharp-rate-on-one-parity). Otherwise suppose $J-h(p)\gt 2B$. Write $r_i$ for the smaller marginal mass of bit i. Then

```math
h(p)<3\log2-2B,\qquad h(r_i)>h(p)+\log(81/64).
```

These imply $p\lt 2/11$, $r_i\gt 3/50$ and $r_i\gt 2p$. For the last inequality the maximum of $h(2x)-h(x)$ for $0\le x\le1/4$ is $\log((1+\sqrt2)/2)\lt \log(81/64)$ by differentiation.

Condition on the majority parity, with law $\mu$. Both values of bit i still have probability at least $(r_i-p)/(1-p)$. By the single-parity calculation and the chain rule,

```math
\begin{aligned} J-H(\nu)&\le J-h(p)-(1-p)H(\mu)\\ &\le (1-p)B+2h(p)-\sum_i r_i h(p/r_i). \end{aligned}
```

Indeed $h(r)-(1-p)h((r-p)/(1-p))=h(p)-r h(p/r)$.

**Two scalar estimates suffice.** For $0\lt u\le1/2$ the function $-(1-u)\log(1-u)/u$ decreases to $\log2$ and is at most $1-u/2$ by the log series. Also

```math
\log x\ge(9/2)h(x)-4\qquad(3/50\le x\le1/2).
```

For this second estimate the difference is concave up to $2/11$ and convex thereafter. It is positive at $3/50$ and the tangent at $1/3$ is positive across the convex interval. Consequently

```math
\begin{aligned} \frac{\sum_i r_i h(p/r_i)-2h(p)}p+B &\ge\sum_i\log r_i+3\log2-\log p-2+p+B\\ &> 10B-14+3\log2-\log p+p+(9/2)h(p)>0 . \end{aligned}
```

The last expression is convex up to $2/11$. Its tangent at $1/12$ exceeds 0.027 at both 0 and $2/11$. The [reader](three_sources.py) bounds the logarithms by rational intervals. This proves $J-H(\nu)\le B$ in the remaining case. The uniform law on three words of one parity attains the entropy bound. Whether a quantum table attains the resulting rate is a separate question.

The argument that a product distribution dominates $(4/9)L$ did not use $M=0$. With nonzero M the [same full-correlation extension](PARITY.md#allowing-nonzero-products-when-the-relay-is-ignored) holds with $4/9$ in place of the earlier sufficient constant.

## A quantum experiment that narrows the other side

Each source independently shares a Bell pair $|\Phi^+\rangle$ and an independent classical bit with its two recipients. They keep the bit private. It determines one of two local settings **pairs**, with

```math
(c,s)= \begin{cases} (a,u)=(1/2,\sqrt3/2)&\text{with probability }p=2223/2500,\\ (b,v)=(73/74,7\sqrt3/74)&\text{otherwise}. \end{cases}
```

Both are unit vectors. Each outer laboratory still chooses its external setting $x=0,1$ independently of the source, then measures $cX+(-1)^x sZ$.

The relay jointly measures the commuting signs of $XZZ,ZXZ,ZZX$ on its halves, in this order. The magnitude for generator i is $w_i=c_i\prod_{j\ne i}s_j$. **If any source sent the second type, reverse one of the three signs** at a smallest $w_i$, choosing uniformly on ties. The reported label y is the resulting triple. The private types and the random choice on a tie are never part of y. This operation uses only relay information and precedes independent erasure.

**Why it works.** Each joint projector is the product of the three sign projectors. It has trace one since every nonempty product of distinct generators is traceless. The relay therefore produces all raw triples uniformly. The sign reversal for any fixed types and choice is a permutation. All eight y have probability $1/8$, with the same distribution of types as before. The conditional outer operator for a raw result is the transpose of the joint projector by the Bell pair identity. Products of two generators contain Y matrices, so every measured proper subproduct has zero mean. The product of three generators is $-XXX$. Thus a single reversal changes the sign of the XXX term while costing only twice the smallest $w_i$ in the sum of the other three signed coefficients.

Write $z=1-p$. The sum T of the three retained magnitudes and the signed fourth weight D are

```math
\begin{aligned} T&=3p^3 a u^2+3p^2 z\, b u^2 +3p z^2(2buv-a v^2)+z^3 b v^2,\\ D&=2(pa)^3-(pa+zb)^3 . \end{aligned}
```

For exactly one second type the two smaller terms have equal magnitude and cancel after reversing one. For exactly two second types the lone first type supplies the smallest term. With three second types all are equal. Averaging symmetrically, the label-weighted Walsh coefficients at 011, 101 and 110 are $y_i T/24$. At 000 the coefficient is $-y_1y_2y_3 D/8$. All others vanish. Hence $M=0$. The reader verifies

```math
0<D<0.006,\quad 0.994<T<0.995,\quad 0.999995<T+D<1 .
```

This last check is important for condition (b). The unmodified sign readings violate it.

**Exact threshold for this example.** After independent erasure the failed attempts have uniform outer signs. Each product probability dominating the remaining loads must give at least $\eta T/3$ to each of 011, 101, 110. Multiply these inequalities and use $p_i(0)p_i(1)^2\le4/27$ at each source. This gives $\eta\le4/(9T)$. Equality is feasible with $p_i(0)=1/3$ since $\eta D\lt 1/27$. The [complete-table criterion](STAR.md#the-criterion) therefore gives

```math
0.44705080 < \eta_{\rm example}=4/(9T)<0.44705081 .
```

Run **python3 -IBS three_sources.py** here. It tests the scalar bounds, evaluates the Pauli projections for every private type, checks all the measured lower products, reconstructs the full table including failures and checks the independent classical simulation at the threshold. It also removes the sign reversal as a control. The choice of angles and frequencies followed a numerical search. All displayed inequalities use exact finite checks or the proof above. This is a quantum construction, with source independence and erasure supplied. A physical run and a derivation of these devices from the repair law remain open.
