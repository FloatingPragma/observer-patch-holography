# One third is sharp even for two quantum sources

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Alice and Charlie have two binary settings each. Bob has no setting and reports one of two results. An independent coin erases Bob's report on some attempts. Keep all attempts, including failures. Suppose the complete table before erasure can be explained by shared classical randomness.

**For two independent quantum sources whose complete table is local with shared randomness before erasure, one third is the largest success rate guaranteeing a model with two independent classical sources.** The [general lower bound](THIRD.md) gives the guarantee. Here a family of two-qubit pairs with two reports has exact thresholds tending to $1/3$. For every rate above $1/3$ some member of the family excludes the independent classical explanation. The limiting preparation itself has no rare reports and gives no exclusion.

The qualification is necessary. If a model with independent classical sources fits at any positive rate, condition that model on Bob's success. Bob has no setting. Success therefore reweights the two hidden variables by a function independent of the wing choices. The new joint distribution is a shared random record, and Bob uses his conditional response. For independent erasure of the target, this reproduces exactly its table before erasure. Thus a table already violating shared locality cannot admit the proposed model at any positive rate.

| Pair amplitude ratio $t^2$ | Critical success rate, rounded |
|---|---:|
| $1/9$ | 0.403306 |
| $1/16$ | 0.372115 |
| $1/64$ | 0.342916 |
| $1/4096$ | 0.333483 |

This settles the universal rate left between the [first two-source bounds](ASYMMETRIC.md#unequal-negative-rates-at-charlie). [Theorem 4](STAR.md#quantum-sources) gives a different guarantee for the full correlations alone. At half success, independent classical sources can reproduce both report frequencies and the mean product of the two signs with each report. The contradiction here uses the individual sign probabilities as well.

## The question the three books answer

Match attempts by an identifier assigned before the trial. On each attempt the two wings choose settings independently of each other and the sources. Alice records one bit, written $x$ or $x'$ according to her setting. Charlie records $y$ or $y'$. A bit can be converted to a sign by taking $(-1)$ to that power. Only one bit per wing is measured on an attempt. Bob records a star, a circle or an erasure. The observers compare the joint probabilities at each setting pair, including the probabilities of the reports themselves.

In a [bilocal explanation](BILOCAL.md#the-three-records), each wing shares one classical variable with Bob, independently of the other source. Every laboratory may use private randomness. In particular Bob may use both variables to determine which reports to erase. In a **shared-local** explanation the two variables may have any joint law. For either classical hypothesis we may include the wings' private randomness in the variables. The two possible answers on a wing then form a list, $(x,x')$ or $(y,y')$. Such lists are part of the classical explanations. No simultaneous readings of incompatible settings are assumed in the quantum experiment.

## The quantum experiment

Take $0<t\le1/3$. Each source sends one qubit to its wing and one to Bob in the pair

```math
\frac{\lvert00\rangle+t^2\lvert11\rangle}{\sqrt{1+t^4}}.
```

The first setting at each wing tests for $\lvert1\rangle$. Alice's second setting tests for $(\lvert0\rangle+\lvert1\rangle)/\sqrt2$. Charlie's second tests for $(t^3\lvert0\rangle+\lvert1\rangle)/\sqrt{1+t^6}$. The indicated projector gives bit one. Bob orders his qubits by source with Alice's first. He reports a star on projection onto the span of

```math
\lvert11\rangle,\qquad
\frac{\lvert01\rangle+t\lvert10\rangle}{\sqrt{1+t^2}}
```

and a circle on the orthogonal complement. Independently keep his report with probability $\eta$.

Set

```math
u=t^2,\qquad A=u^4,\qquad B=\frac{u^2}{1+u},\qquad
W=1+u^3,\qquad D=(1+u^2)^2.
```

Write probabilities before erasure as masses divided by $D$. Contracting the two pairs against Bob's projectors gives the following unnormalized operators on the wings. For each report sum the outer products of its two displayed vectors.

| Report | First vector | Second vector |
|---|---|---|
| Star | $\sqrt A\lvert11\rangle$ | $\sqrt B(\lvert01\rangle+t\lvert10\rangle)$ |
| Circle | $\lvert00\rangle$ | $\sqrt B(\lvert10\rangle-t\lvert01\rangle)$ |

Ignoring Bob, the wings are independent. Write $p=\Pr(x=1)=\Pr(y=1)$ and $Q=\Pr(y'=1)/p$. Then

```math
p=\frac{u^2}{1+u^2},\qquad \Pr(x'=1)=\frac12,\qquad
Q=\frac{1+u}{W}.
```

The star has zero mass at $x=y=0$. The masses of two ones at the four setting pairs are

| Pair | $xy$ | $xy'$ | $x'y$ | $x'y'$ |
|---|---:|---:|---:|---:|
| Star | $A$ | $H=A(1+B)/W$ | $J=(A+B)/2$ | $K=(A+B(1+u^2)^2)/(2W)$ |

Their difference

```math
d=H+J-K=\frac{A u}{2W}\left(1+\frac{2}{1+u}+u^2\right)
```

is small even compared with $A$. This forces most of the rare reports to use specific lists in any classical explanation.

## A shared explanation of the entire table

The following explicit assignment checks the shared-local premise. Each row gives four masses for fixed first answers $x,y$ and a report. They are the total $M$, the part $L$ with $x'=1$, the part $R$ with $y'=1$, and the part $S$ with both. Thus the masses for $x'y'=00,01,10,11$ in that row are $M-L-R+S,R-S,L-S,S$. Omitted rows have zero mass.

| Report | $xy$ | $M$ | $L$ | $R$ | $S$ |
|---|---|---:|---:|---:|---:|
| Star | 11 | $A$ | $d$ | $d$ | $d$ |
| Star | 10 | $Bu$ | $Bu/2$ | $H-d$ | $H-d$ |
| Star | 01 | $B$ | $J-d$ | $B/W$ | $J-d$ |
| Circle | 00 | $1$ | $1/2$ | $(u^3+Bu)/W$ | $(u^3+Bu(1-u)^2)/(2W)$ |
| Circle | 10 | $B$ | $B/2$ | $Bu^3/W$ | $0$ |
| Circle | 01 | $Bu$ | $Bu/2$ | $0$ | $0$ |

For $0<u\le1/9$ we have $0<d\le A/6$ and $A\le H\le A+d$. Indeed $B\ge u^3$, $B\le u^2$ and $2/(1+u)+u^2\le2$. Also $A\le Bu/2$, $J\le B/W$ and $(u^3+Bu)/W<1/2$. These bounds make every assigned mass nonnegative.

To check the readings, the star has total mass $A+B(1+u)$ and one-bit masses $A+Bu,(A+B(1+u))/2,A+B,H+B/W$ at $x,x',y,y'$ respectively. Its two-bit masses are those in the first table. For the circle the corresponding single masses are $B,(1+B(1+u))/2,Bu,(u^3+Bu+Bu^3)/W$. Its two-bit masses are $0,Bu^3/W,Bu/2,(u^3+Bu(1-u)^2)/(2W)$. These are precisely the projections of the displayed vectors. Singles, coincidences and the report total determine each binary table. Draw the lists and report using these masses divided by $D$, then erase independently. This gives every probability including failures.

## Three necessary products

For any pair of deterministic lists put

```math
F=xy'+x'y-x'y'+(1-x)(1-y).
```

The value is zero or one. When $F=0$, the events $xy=1$, $xy'=1$, $x'y=1$ force respectively the list pairs $(10,10)$, $(11,01)$, $(01,11)$. For example with $x=y=1$ the expression is $x'+y'-x'y'$, so both primed answers must vanish. With $x=1,y=0$ it is $y'(1-x')$, and with $x=0,y=1$ it is $x'(1-y')$.

Multiplying by the indicator of a retained star and averaging gives $\eta d/D$ for the quantum target. Every bilocal model must therefore supply at least $\eta(A-d)/D$, $\eta(H-d)/D$ and $\eta(J-d)/D$ on the respective pairs of lists. There is no restriction on how Bob selects these successes.

Define the normalized requirements

```math
z=\frac{A-d}{A},\qquad h=\frac{H-d}{A},\qquad
\ell=\frac{2(J-d)}{pD}.
```

Write Alice's and Charlie's independent list priors in order $11,10,01,00$. Their observed single probabilities, including failures, force the form

```math
P=(pr,p(1-r),1/2-pr,1/2-p+pr),\qquad
T=(ps,p(1-s),p(Q-s),1-p-pQ+ps)
```

for some $r,s\in[0,1]$. Since $p^2D=A$, the necessary products read

```math
\eta z\le(1-r)(1-s),\qquad
\eta h\le r(Q-s),\qquad
\eta \ell\le (1-2pr)s .
```

**The universal constant.** Add the inequalities. The right side is $1+r(Q-1)-2prs\le Q$. As $u\downarrow0$, $z,h,\ell,Q$ all tend to one. Thus any fixed $\eta>1/3$ fails for sufficiently small positive $u$. The [one-third guarantee](THIRD.md#the-product-bound-on-lists) applies to all members of this family, since the wings are independent when Bob is ignored and the full table is shared-local. This proves sharpness for independent quantum sources with a shared-local table before erasure, even for two reports.

## Exact critical rate at positive amplitude

For each $0<u\le1/9$ define

```math
f(r)=\frac{1}{z/(1-r)+\ell/(1-2pr)},\qquad
g(r)=\frac{Q}{h/r+\ell/(1-2pr)}.
```

Use continuous endpoint values. There is a unique crossing $f(r_{\ast})=g(r_{\ast})$. **The table is bilocal exactly when $\eta\le\eta_{\ast}=f(r_{\ast})$.** In particular $r_{\ast}$ is obtainable from a quadratic equation.

### Necessity and the crossing

At positive success the three inequalities give $0<r<1$ and $s\ge\eta \ell/(1-2pr)$. Substitution gives $\eta\le\min(f(r),g(r))$. On this parameter range,

```math
5/6\le z\le h\le1,\qquad 8/9<\ell<1-p,\qquad
p\le1/82,\qquad 1\le Q\le10/9.
```

The bounds on $\ell$ follow by writing $\ell=(1/(1+u)+u^2(1-2d/A))/(1+u^2)$. The function $f$ decreases strictly, and $g$ increases strictly since $h/r^2>2p\ell/(1-2pr)^2$. They cross inside $(2/5,3/5)$. At $r=2/5$ the difference

```math
\frac{h}{r}-\frac{Qz}{1-r}-(Q-1)\frac{\ell}{1-2pr}
```

is positive by $h\ge z\ge5/6$ and $Q\le10/9$. At $3/5$ it is negative by $h\le1$ and $z\ge5/6$. This proves necessity. At $r=1/2$ both bounds exceed $1/3$. Using $r_{\ast}>2/5$ in $f$ gives $\eta_{\ast}<9/20$.

### The independent model at the crossing

Set $r=r_{\ast}$, $\eta=\eta_{\ast}$ and $s=\eta \ell/(1-2pr)$. These make all three product inequalities equalities, with $8/27<s<1/2$. For the upper bound use $\eta<9/20$ and $2p\le1/41$. Both priors are nonnegative.

Let $M_{ij}$ be the shared mass summed over reports on each pair of lists $i,j$ in the six-row table. We check

```math
\eta M_{ij}/D\le P_i T_j.
```

The three distinguished cells have masses $A-d,H-d,J-d$, respectively. They have equality. The following covers all other cells.

* **Charlie 00.** His prior exceeds $0.97$. With Alice's first bit one, either of her lists has shared mass in this column at most $B(1+u)/2$, since in each row with $xy=10$ the primed Alice bit is fair. After division by $D$ this is at most $p/2$, while either Alice prior exceeds $2p/5$. With her first bit zero, either prior exceeds $0.48$ and even the entire unit mass scaled by $\eta$ fits.
* **Charlie 10 or 01.** With Alice's first bit zero, the shared probability on either list is bounded by $p/2$ in column 10 and by $pQ/2$ in column 01. Use independence of the primed Alice reading and the corresponding Charlie reading. Her prior exceeds $0.48$ and Charlie's exceeds $p/2$ or $pQ/2$ respectively, so the scaled probability fits. With Alice's first bit one, the two remaining cells are $(11,10)$ of zero mass and $(10,01)$ of mass $Bu^3/W\le A/9$. The latter prior product exceeds $p^2/5$.
* **Charlie 11.** Cell $(10,11)$ has zero mass. Cell $(11,11)$ has mass $d\le A/6$, and $rs>(2/5)(8/27)>\eta/6$. It remains to check $(00,11)$ of mass $B/W-(J-d)$. Compare it with equality at $(01,11)$. We need

```math
(1-p)(J-d)\ge(1/2-pr)B/W.
```

This holds since $J-d\ge B/2+A/3$, $A/B=u^2(1+u)$ and $(1/2-pr)/(1-p)\le1/2+u^2/10$.

On each supported pair Bob can therefore report each label with probability $\eta$ times its shared probability on that pair divided by $P_iT_j$. He fails with the remaining probability. The two priors give the independent visible marginals. Subtracting the two successful tables leaves exactly the required failures. This also works at smaller rates.

## An inequality allowing imperfect zeros

Here use population probabilities including the probability of a retained star. Let $Z,H_1,J_1,K_1$ be the four joint probabilities of two ones alongside that report, in the same order as above. Let $V$ be the joint probability of two zeros at the unprimed pair alongside it. Define

```math
d_1=H_1+J_1-K_1+V .
```

Write $a,a',b,b'$ for the four unconditional probabilities of one at $x,x',y,y'$ respectively, with the other setting fixed at its first choice. For $a,a'>0$, every bilocal table satisfies

```math
\frac{Z+H_1-2d_1}{a}+\frac{J_1-d_1}{a'}\le\max(b,b').
```

Indeed the same zero-or-one score gives the three list lower bounds $Z-d_1,H_1-d_1,J_1-d_1$. If the two $11$ priors are $ar$ and $v$, the sum on the left is at most $(1-r)(b-v)+r(b'-v)+(1-ar/a')v\le\max(b,b')$.

At $t=1/3$, $\eta=1/2$ the two numerators are $12393/98170400$ and $67149/24542600$, with $a=b=1/82$, $a'=1/2$ and $b'=81/5986$. Suppose each of the five joint probabilities and four marginals differs from its target by at most $\tau=3\cdot10^{-6}$ in absolute value. The first numerator loses at most $8\tau$ and the second at most $3\tau$ by expanding $d_1$. Even then the gap is at least

```math
\frac{12393/98170400-8\tau}{1/82+\tau}
+\frac{67149/24542600-3\tau}{1/2+\tau}
-\frac{81}{5986}-\tau>0.0003.
```

This bound is on the probabilities themselves. Finite observations would need a simultaneous error analysis.

For a finite test under concealed random pairing, [ten counts](RETAINED.md) suffice. The classical bound there allows arbitrary local memory.

## Checks and scope

Run `python3 -IBS two_limit.py` in this directory. The [exact replay](two_limit.py) contracts the four-qubit projectors, checks the shared table against all joint readings, enumerates the deterministic scores, computes the crossing using [quadratic-field arithmetic](third.py), and tests every reported and failed probability of the independent model at the crossing and at one third. The interval arguments cover all $0<t\le1/3$.

These are results for a supplied quantum experiment. The devices, setting independence, erasure process and matched trial identifiers are premises. They confer no physical clock or source calibration on the repair law. The experimental task in PC-011629 remains open.
