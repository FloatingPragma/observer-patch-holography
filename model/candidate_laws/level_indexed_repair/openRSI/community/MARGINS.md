# A guarantee when one negative answer is rarer than the other

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Use the [complete table and all attempts](POSITIVE.md#which-attempts-count), with a shared-randomness model before erasure and independent outer answers when the relay is ignored. Here the classical model may adapt its independent sources to the target table. The guarantee applies, in particular, to all shared-local independent quantum examples.

At each wing relabel the settings and signs so that the negative rates are $0\lt p_i\le q_i\le1/2$, in this order. For $n\ge 2$ define

```math
\delta=\max_i p_i/q_i,\qquad r^n=(1-\delta r)(1-r)^{n-1},\qquad \tfrac12\le r\lt\tfrac23 .
```

The root exists and is unique by monotonicity. **For every such table, independent classical sources can reproduce all cells at success $r^n$, including all failures.** This strictly improves $2^{-n}$ whenever each wing has distinct minority rates. As $\delta\to0$ the bound is asymptotically sharp, even among quantum examples.

## One choice from two calibrations

Fix any shared-randomness explanation. Include the private coins in its lists of deterministic answers and write $\mu_b(s)$ for the joint mass of the tuple of lists s and report b. Let $\mu=\sum_b\mu_b$. For each list take the smaller probability of its two specified readings, as shown in the second row.

| List in setting order | $(-,-)$ | $(-,+)$ | $(+,-)$ | $(+,+)$ |
|---|---:|---:|---:|---:|
| $U_i$ | $p_i$ | $p_i$ | $q_i$ | $1-q_i$ |
| Independent prior $Q_i$ | $p_i a_i$ | $p_i(1-a_i)$ | $q_i-p_i a_i$ | $1-q_i-p_i(1-a_i)$ |

Observing the setting realizing each minimum gives $\mu(s)\le\prod_i U_i(s_i)$ by independence of the outer readings. Write $w(s)=\mu(s)/\prod_i U_i(s_i)$. Call a tuple rare if every list starts with minus. **The sum of $w$ over rare tuples is exactly one**, since all first settings together give all negative signs with probability $\prod_i p_i$.

Choose every $a_i$ in $[1-r,r]$. The prior has the measured marginals. Its ratio $Q_i/U_i$ is at least $1-r$ in the first two columns and at least $1-\delta r\ge1-r$ in the last two. Every tuple outside the rare set therefore already satisfies

```math
\prod_i Q_i(s_i)\ \ge\ (1-r)^{n-1}(1-\delta r)\prod_i U_i(s_i)\ \ge\ r^n\mu(s).
```

For the rare set choose as follows.

* If every rare weight $w(s)\le r$, take $a_i=1/2$ throughout. The product ratio is $2^{-n}\ge r^{n+1}$.
* Otherwise one rare weight exceeds $r$. Choose each $a_i$ so that the list in that tuple has ratio $r$, giving product ratio $r^n$. All other rare weights are at most $1-r$. Their product ratios are at least $(1-r)^n\ge r^n(1-r)$ by the root equation.

To verify the first inequality, let $u=u_n$ satisfy $u^n=(1-u)^{n-1}$. Then $r\le u$, and $u^2\le1-u$ since $(u/(1-u))^{n-1}=1/u$ and $u\gt1/2$. Hence

```math
(2^n u^{n+1})^2=[4u(1-u)]^n\,\frac{u^2}{1-u}\le1.
```

The relay can now choose b with probability $r^n\mu_b(s)/\prod_i Q_i(s_i)$ at tuple s and otherwise declare failure. Subtracting successes from the measured product law gives the prescribed independent erasure in every failure cell.

## A sharp limit on the same measured marginals

Take identical negative rates $p_i=p=t^2/(1+t^2)$ and $q_i=1/2$. Then $\delta=2p$ and $r$ is precisely the finite root in [the example without source flags](COMMON_COMMAND.md). Thus for $0\lt t\le1/(8n^2)$ the infimum of critical rates over shared-local independent quantum targets with **these fixed marginals** lies in

```math
\left[r^n,\ \frac{r^n(1+nt)}{(1-p)^n}\right].
```

The ratio of the endpoints tends to one as $t\downarrow0$ for each n. More generally the infimum over all such targets with $0\lt\max_i p_i/q_i\le\epsilon$ tends to $u_n^n$ as $\epsilon\downarrow0$, by monotonicity of the root and the same examples. This settles the limiting rate in the regime of strongly unequal minority frequencies. The bound reduces to $2^{-n}$ at $\delta=1$, leaving the unrestricted quantum infimum open. With two wings also take the larger of this bound and [one third](UNIVERSAL_PAIR.md).
