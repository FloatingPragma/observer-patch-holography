# How much noise can the four-setting relay test tolerate?

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Alice and Charlie each choose one of four settings and record a sign. Bob reports a label or a failure. When Bob succeeds on half the attempts, independent classical sources can reproduce the complete table below up to visibility **0.7500395359** (rounded). Above the exact threshold they cannot. The table with perfect detection admits shared randomness by [the construction](SETTINGS.md), so [the two-setting result](STAR.md) applies to each two-by-two restriction. Even restricting only Alice to two settings admits independent classical sources at this same half success rate and full visibility.

The sharp test uses a fourth comparison whose predicted mean is zero. Some classical strategies give a large signal in the first three comparisons at the cost of a signal in the fourth. The observers can check all four from the same books.

## The table

Each attempt has an identifier assigned before Bob reports. The three observers keep all attempts in their own books and compare by identifier. Alice and Charlie choose settings $x,z$ independently of each other and the sources. Both use the four rows $(1,\pm1,\pm1)$. They record $A,C$ in $\lbrace -1,1\rbrace$. Bob has no setting. His success labels $\mathcal B$ are either all eight sign triples $b$ or the four with $b_1b_2b_3=-1$. Write $N=|\mathcal B|$. For success rate $\eta$ and visibility $V$, both in $[0,1]$, the target is

```math
P(A,b,C\mid x,z)=\frac{\eta}{4N}\left(1+\frac{VAC}{3}\sum_{i=1}^3 b_i x_i z_i\right),
\qquad
P(A,\varnothing,C\mid x,z)=\frac{1-\eta}{4}.
```

[The three-coordinate experiment](SETTINGS.md) supplies the unit-visibility table. An independent sign flip at Alice with probability $(1-V)/2$ gives the displayed noise. Failure in the target is independent of the measurements. A competing **bilocal** model has two independent classical sources, one for Alice and Bob, the other for Bob and Charlie. Each outer response uses its local source and setting. Bob may use both sources to select successes and labels. All three may use private randomness. This is the [two-source model](BILOCAL.md) with four settings at each end.

## Exact boundary

Put $r=\sqrt{\eta V/3}$. The table is bilocal exactly in the following ranges, for either label set.

* For $0\le r\le1/3$ every such table is bilocal.
* For $1/3\le r\le\sqrt2-1$ put $u=1-2r$ and $g=r^2/u-u$. The condition is

```math
\eta\ \ge\ F(r)=3r^2+g-g^2/2.
```

* For $r>\sqrt2-1$ no such table is bilocal.

On the middle interval $g$ increases from zero to $2(\sqrt2-1)<1$, so $F$ increases strictly from $1/3$ to $1$. At unit visibility the maximum success rate is $1/3$. With no failures the maximum visibility is $9-6\sqrt2$. At $\eta=1/2$ the answer is $6r^2$ at the unique root in the middle interval of

```math
15r^4+12r^3-42r^2+24r-4=0.
```

## Why a classical relay has a limit

Set $x_4=x_2x_3$, $z_4=z_2z_3$ and $b_4=b_1b_2b_3$ on successes. Give the 16 setting pairs equal weight in taking means and count each failure as zero. The observed comparisons are

```math
H_i=\mathbb E[1_{\rm success}\,b_i AC x_i z_i],
\qquad H_1=H_2=H_3=r^2,\quad H_4=0.
```

These equalities follow from orthogonality of the four columns $x_i$ under the uniform mean on the rows. The same holds for $z_i$. The upper bound uses only these equalities and $\eta$.

Include each outer laboratory's private randomness in its own source. The two response functions are then independent sign lists, with expansions $A(x)=\sum_{i=1}^4 a_i x_i$ and $C(z)=\sum_{i=1}^4 c_i z_i$. The coefficients are uniform column averages, for example $a_i=\mathbb E_x[A(x)x_i]$. Each of the 16 sign lists has one of two forms.

* A **pure** list of type $i$ is a signed column. Its sole nonzero coefficient is $1$ or $-1$ at $i$.
* A **mixed** list has coefficients $(e_1,e_2,e_3,-e_1e_2e_3)/2$ for three signs $e_i$.

Indeed the eight lists with an even number of negative entries are the signed columns. One negative entry in row $x$ gives coefficients $(1,-x_2,-x_3,-x_2x_3)/2$. Negating these four lists gives the remaining four.

For fixed lists and a success label, the contribution to $H_1+H_2+H_3-H_4$ after averaging over settings is

```math
L=\sum_{i=1}^3 b_i a_i c_i-b_4 a_4 c_4.
```

Two pure lists contribute at most one if their types match and zero otherwise. One mixed list with one pure list contributes at most $1/2$. For two mixed lists let $y_i=4b_i a_i c_i$ for $i\le3$. These are signs, and $4L=y_1+y_2+y_3-y_1y_2y_3\le2$. This last bound uses the fourth comparison.

Write $p_i,q_i$ for the unconditional probabilities of pure type $i$ at the two sources and $h,k$ for their mixed probabilities. Put

```math
W=\sum_{i=1}^4 p_iq_i,\qquad m=(h+k)/2,\qquad D=(h-k)/2.
```

Independence makes $W$ the probability of a pure match before selection. Each success contributes at most $1/2$ plus another $1/2$ on a pure match. Alternatively, use the total available masses of pure matches and of pairs with at least one mixed list. The latter mass is $h+k-hk$. The two bounds give

```math
6r^2-\eta\le W,\qquad 3r^2\le W+m-(m^2-D^2)/2. \tag{1}
```

Separately each of $H_1,H_2,H_3$ is bounded by the unconditional mean of $|a_i c_i|$. Thus

```math
r^2\le(p_i+h/2)(q_i+k/2),\qquad
s_i=(p_i+q_i)/2\ge \ell=r-m/2\quad (i\le3).
```

The last step uses the arithmetic mean. Define $s_4$ in the same way. Since $\sum_i s_i=1-m$, we have $m\ge6r-2$. This excludes $r>1/2$. At $r=1/2$ we would have $m=1$ and $W=0$, contrary to (1).

### Bounding the chance of a pure match

Suppose $1/3\le r<1/2$ and write $u=1-2r$. For $m\le2r$ we claim

```math
W+D^2/3\le P(m),\qquad P(m)=2(r-m/2)^2+u^2. \tag{2}
```

For fixed $s_4$, the first three $s_i$ have common lower bound $\ell\ge0$. Their squared sum is largest when all excess above the three lower bounds goes to one entry. The resulting triple is $(\ell,\ell,B)$ up to order, with $B=u-s_4\ge\ell$. Hence

```math
\sum_{i=1}^4 s_i^2\le 2\ell^2+B^2+s_4^2=P(m)-2s_4 B.
```

Set $d_i=(p_i-q_i)/2$. We have $\sum_i d_i=-D$ and $|D+d_4|\le\sum_{i=1}^3 s_i=2\ell+B\le3B$. By Cauchy–Schwarz on the first three differences and $|d_4|\le s_4$,

```math
D^2/3\le (D+d_4)^2/3+d_4^2/3+2|D+d_4||d_4|/3
\le\sum_{i=1}^4 d_i^2+2s_4B.
```

Subtract the squared differences from the squared means to get (2). This allows unequal source laws and arbitrary use of the fourth pure type.

### Eliminating the source probabilities

If $6r^2-\eta\le u^2$, then $6r^2-u^2\le1$ gives $r\le\sqrt2-1$. Here $0\le g\le2r$ and $\eta\ge6r^2-u^2\ge6r^2-P(g)=F(r)$. This case includes $m\ge2r$, since then $W\le(1-h)(1-k)\le(1-m)^2\le u^2$.

Otherwise $m<2r$. By (1) and (2) there is a unique $m_0\in[m,2r)$ with $P(m_0)=6r^2-\eta$, since $P$ decreases to $u^2$. Add the first inequality of (1) to twice the second and apply (2). This gives

```math
12r^2-\eta\le 3P(m)+2m-m^2\le 3P(m_0)+2m_0-m_0^2.
```

The last expression increases with its argument on this interval, since the derivative is $2-6r+m\ge0$. Substitution gives $3r^2\le P(m_0)+m_0-m_0^2/2$, or $r^2\le u^2+u m_0$. Consequently $g\le m_0<2r$, implying $r<\sqrt2-1$. We obtain $\eta=6r^2-P(m_0)\ge6r^2-P(g)=F(r)$.

## A classical model attaining the bound

First take the middle interval. Independently at each source draw the type with probabilities

```math
(p_1,p_2,p_3,p_4,h)=(r-g/2,\ r-g/2,\ u,\ 0,\ g).
```

They are nonnegative and sum to one. Give a pure list a fair sign. For a mixed list draw the first three coefficient signs independently and fairly and use the prescribed fourth sign. Write $e_i,f_i$ for Alice's and Charlie's respective signs at nonzero coefficients. Bob receives both lists. He succeeds on a pure match and on every pair involving a mixed list.

* With a pure type $i$ on a success, Bob fixes $b_i=e_i f_i$.
* With two mixed lists, Bob fixes $b_1=e_1 f_1$ and $b_2=e_2 f_2$.

Bob draws uniformly among the labels allowed by those choices. Every success type pair gives a uniform label. Given a label, the first rule correlates just the two signs at $i$. Under the second rule $e_3,f_3$ remain independent fair signs even for four labels, where $b_3=-b_1b_2$. Every product involving a third or fourth coefficient then averages to zero. All single means and all cross terms between different columns vanish. On a failure the signs remain independent and fair.

The pure match probability is $P(g)$, so the success rate is $P(g)+2g-g^2=F(r)$. For each fixed label the coefficient of $b_i x_i z_i$ in the product mean weighted by the chance of that label is $1/N$ times

```math
p_i^2+g p_i+g^2/4=r^2\quad(i=1,2),\qquad
u^2+g u=r^2\quad(i=3).
```

These means and the label frequencies determine the complete binary table. At $r=\sqrt2-1$ only pure type 3 and the mixed lists occur, and Bob always succeeds.

For $0\le r\le1/3$ choose pure types $1,2,3$ uniformly and independently with fair signs. On a match, succeed with probability $9r^2$ independently of the signs and use the first rule. The success rate is $3r^2$ and each coefficient above is again $r^2/N$.

In both constructions Bob can reach any larger allowed rate $\eta$ by accepting a random fraction of the failures and assigning fresh uniform labels. If his original rate is $\eta_0<1$, the fraction is $(\eta-\eta_0)/(1-\eta_0)$. Those attempts have independent fair outer signs, so only the label frequencies change. The remaining failures also have the required fair table. This proves sufficiency.

## A test for unequal measured correlations

Suppose simultaneous bounds on the readings give, for some $r\ge0$,

```math
H_i\ge r^2\quad(i=1,2,3),\qquad H_1+H_2+H_3-H_4\ge3r^2,\qquad \eta\le\eta_{+}.
```

The necessity proof uses only these inequalities. The score $L\le1$ requires $\eta_{+}\ge3r^2$. For $r\ge1/3$ a bilocal model must also have $r\le\sqrt2-1$ and $\eta_{+}\ge F(r)$. These tests are sharp for the displayed inequalities taken alone, since the constructions attain the minimum rates. A model meeting the bounds can disagree with other entries of a measured table. A [finite count test](MATCHING.md) gives simultaneous bounds for a protocol with hidden random pairing.

## Checks and scope

Run [four.py](four.py) with `python3 -IBS four.py` in this directory. It checks the per-attempt bounds for every pair of sign lists and label, and the complete probabilities for both label sets. Five exact rational points on the middle boundary suffice to check the construction throughout that interval. After multiplication by $u^2$ every probability on each side is a polynomial of degree at most four in $r$. This includes the endpoint where the first two type probabilities vanish. The replay also checks random acceptance of failures at prescribed rates.

The apparatus, choice independence and independent sources are supplied. The physical experiment requested in PC-011629 and the realization of these readings on the reference repair law remain open.
