# A rare relay label separates three independent sources from shared randomness

**2a · [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) · Conditional counterexample.** The answer to the [question about biased outcomes](STAR.md#quantum-sources) is **no** in general. Three independent quantum sources give a table that shared classical randomness reproduces in full. Erase the relay label independently on 72% of attempts. At the remaining success rate

```math
\eta=7/25<2^{-3/2}
```

three independent classical sources cannot reproduce the complete table. They **can** reproduce its label frequencies and full correlations, as [Theorem 4](STAR.md#quantum-sources) requires. The separation comes from comparing those products with the individual signs on all attempts and with the individual signs beside one rare relay label.

[Exact construction, all table entries and controls](rare.py) · [Definitions and independent-source criterion](STAR.md#the-criterion)

## What the four observers record

Use the [star experiment](STAR.md#what-the-observers-record-and-compare) with three outer laboratories and one relay. Each laboratory independently chooses a setting $x_i=0,1$ and records a sign $a_i$. All choices are independent of the sources and relay. The relay has no setting. Match the four records by an attempt identifier fixed before the report. Keep every attempt. The relay has eight possible ordinary labels and one separate failure label. In the target experiment only the label gets erased. A competing classical relay may use all three source variables to select its successful reports.

Use $P$ for the pre-erasure table and $P_\eta$ for the table including failures. Write $L_\eta(t)$ for [the sum of absolute Walsh coefficients](STAR.md#what-the-observers-record-and-compare) computed **after** erasure, with label probabilities included. In particular

```math
L_\eta(111)=\sum_b\left|\frac18\sum_{x,a}(-1)^{x_1+x_2+x_3}a_1a_2a_3 P_\eta(a,b\mid x)\right|.
```

Let $R$ be one specified relay label. Let $m_i$ be the mean of sign i averaged equally over its two settings and summed over all reports, including failure. Compute

```math
Y=P_\eta(R)-\sum_{i=1}^3\sum_{x_i=0}^1 P_\eta(a_i=+1,R\mid x_i).
```

The terms are joint probabilities per attempt. No correction by a success probability enters the test.

## An inequality for independent classical sources

Every such complete table satisfies

```math
\boxed{L_\eta(111)^{1/3}+2\max(0,Y)^{1/3}\le 1-\frac{m_1+m_2+m_3}{3}.}
```

Include each laboratory's private randomness in its own source. Its two answers now have the deterministic form $r_i(-1)^{t_ix_i}$ with sign $r_i$ and bit $t_i$. Let $p_i$ be the probability of changing sign between the settings and $q_i$ the probability of giving the constant negative sign. The remaining probability gives the constant positive sign, so $p_i+2q_i=1-m_i$.

* The Walsh sum at 111 selects just those instructions where all three signs change. The triangle inequality over all reports gives $L_\eta(111)\le\prod_i p_i$ by independence.
* On a report R, every instruction except three constant negative signs gives at least one positive answer among the six possible single-laboratory answers. The union bound therefore puts mass at least Y on R with three constant negative signs. Dropping the requirement of R only increases the mass, giving $Y\le\prod_i q_i$ by independence.

Apply the arithmetic-geometric mean inequality separately to the three p and the three q. The bound allows arbitrary selection by the competing relay, even when that selection correlates the signs on the successful attempts.

## A quantum preparation and a shared classical account

Each source independently emits

```math
\frac{7|00\rangle+|11\rangle}{\sqrt{50}},\qquad d=1/50.
```

The outer measurement is $cZ+(-1)^{x_i}sX$ with $c=143/145$, $s=24/145$. These coefficients satisfy $c^2+s^2=1$. The relay measures its halves in the following orthonormal basis.

| Relay label | Basis vector |
|---|---|
| 000 | $\lvert 000\rangle$ |
| $R=111$ | $\lvert 111\rangle$ |
| $z\sigma$ for $z=001,010,011$ and $\sigma=\pm1$ | $(\lvert z\rangle+\sigma\lvert\bar z\rangle)/\sqrt2$ |

Here $\bar z$ complements each bit. The individual report R identifies trials on which all three laboratories are very likely to see a negative sign. The six superpositions supply a product depending on all three settings.

For a word z put $w_z=d^{|z|}(1-d)^{3-|z|}$, where $|z|$ counts ones. The first two labels have probabilities $w_{000},w_{111}$ respectively. Each superposition label has probability $(w_z+w_{\bar z})/2$. To give the complete table define

```math
D_z(a)=w_z\prod_{i=1}^3\frac{1+a_i(-1)^{z_i}c}{2},\qquad
V=2\sqrt{d(1-d)}s=168/3625,\qquad e=V^3/8.
```

At either individual label the probability $P(a,z\mid x)$ equals $D_z(a)$. For a superposition label the unnormalized outer vector is $(\sqrt{w_z}|z\rangle+\sigma\sqrt{w_{\bar z}}|\bar z\rangle)/\sqrt2$. The two words differ in every position. Only the product of all three off-diagonal measurement entries contributes to their interference, giving

```math
P(a,z\sigma\mid x)=
\frac{D_z(a)+D_{\bar z}(a)}2
+\frac{e}{8}\,\sigma\,a_1a_2a_3(-1)^{x_1+x_2+x_3}.
```

**Shared randomness reproduces the complete table.** For either individual relay label use setting-independent signs with the indicated masses. For each superposition label the first term in the last display is at least $\sqrt{D_z(a)D_{\bar z}(a)}=e/8$ for every a. Assign the excess to constant signs a. Use the remaining mass e at this label to draw three initial signs uniformly subject to product $\sigma$ and have every laboratory reverse its sign on setting 1. This gives precisely the second term together with the missing $e/8$ in every cell. These joint draws of label and instructions are independent of all settings. In particular the table satisfies condition (b) before erasure.

In both descriptions apply an independent erasure, retaining each label with probability $\eta$ and replacing it by failure otherwise. Ordinary entries acquire a factor $\eta$. On failure the joint entries are

```math
P_\eta(a,\varnothing\mid x)=(1-\eta)\prod_i\frac{1+a_i m}{2},
\qquad m=c(1-2d)=3432/3625 .
```

This follows by summing the ordinary entries before erasure. All three all-attempt means are m.

## The contradiction at 28% success

Each of the six superposition labels contributes $\eta e$ to $L_\eta(111)$. The other reports contribute zero. At R each laboratory gives a positive sign with probability $(1-c)/2$ on either setting. Thus

```math
L_\eta(111)=\eta\frac34 V^3,\qquad
Y=\eta d^3\big[1-3(1-c)\big].
```

At $\eta=7/25$, direct cubing gives

```math
L_\eta(111)>(275/10000)^3,\qquad Y>(129/10000)^3.
```

The left side of the independent-source inequality exceeds $533/10000$ while the right side is $193/3625\lt 533/10000$. This rules out every independent classical account of the complete table. The same test excludes larger success rates for this preparation.

**Two controls.** The full correlations alone satisfy [Theorem 1](STAR.md#the-criterion) at this same rate. The product averaged over labels gives $M(000)=m^3$ and zero elsewhere. Condition (b) follows from the shared model. For (c), the [exact check](rare.py) verifies domination by the product with $p_i(1)=3/100$ at all three laboratories.

At a lower success rate of $1/5$, even the **complete table** admits an independent classical account. Draw each instruction independently with $p_i=1/40$ and $q_i=(1-m-p_i)/2$, splitting the sign-changing mass equally between the two initial signs. For each instruction triple, the reader verifies that one fifth of the shared model's mass summed over ordinary labels fits inside its independent probability. The relay allocates these masses to the ordinary reports and the remainder to failure, dividing by the independent probability for its response probabilities. The independent signs have the required unconditional product distribution at every setting. Subtracting the successful entries gives the exact failure entries.

Run **python3 -IBS rare.py** for the rational checks and add **--table** to print all 576 probabilities including failures. The check evaluates the Born rule directly and rebuilds the tables from both classical constructions. The angle was chosen to separate the two sides of the inequality. The [sharp threshold](RARE_LIMIT.md) for this preparation lies between 0.27824127 and 0.27824128. A [finite trial design](BATCH.md) uses a more frequent report. See also the [two-source separation](FLAGS.md). The argument here concerns three supplied quantum sources with two settings and two outcomes per laboratory. It gives no physical run on the repair law or experimental certification of source independence.
