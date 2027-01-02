# Complete biased tables with one fixed choice of source strategies

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Each of $n$ outer laboratories has two settings and two outcomes. Suppose the **complete** table before erasure admits a shared-randomness explanation, and the outer answers are independent when the relay report is ignored. If the relay independently erases its report on all but a fraction $\eta\le 2^{-n}$ of the attempts, independent classical sources can reproduce **every entry**, including the failures. The guarantee holds for arbitrarily biased answers.

**Exactly $2^{-n}$ is optimal with one fixed calibration** when every outer outcome has positive marginal probability. Here the simulator must choose the distributions of the outer response strategies from the measured outer marginals alone. Only the relay rule can change from one target table to another. For an individual table the simulator can choose different source strategies and the allowed rate can be higher. The lower bound applies to that ordinary problem too. The optimality proof uses the fixed calibration restriction.

[Exact replay](positive.py) · [Full correlations and complete tables](STAR.md) · [More settings](SETTINGS.md)

## Which attempts count?

Use the [star experiment](STAR.md#what-the-observers-record-and-compare) with independent settings and no relay setting. Keep the trial identifiers, setting and outcome at each outer laboratory, and all reports including a separate erasure label. Write $P(a,b\mid x)$ for the target before erasure, with $x=(x_1,\ldots,x_n)$ and $a=(a_1,\ldots,a_n)$. The two assumptions are

1. $P$ admits a classical model with shared randomness, allowing dependent sources.
2. $\sum_b P(a,b\mid x)=\prod_i p_i(a_i\mid x_i)$ for the measured outer marginals $p_i$.

The target after erasure has entries $\eta P(a,b\mid x)$ and $(1-\eta)\prod_i p_i(a_i\mid x_i)$ for failure. A rival with independent sources may make its acceptance depend on everything it receives from the sources.

Both assumptions are necessary for such a rival at any positive rate. Ignore the report to see the second. Restrict a rival's hidden-variable law to successes to see the first. Selection uses no settings and can correlate the retained variables. For independent quantum sources the second assumption holds by ignoring the relay. The first still requires locality of the **whole** pre-erasure table. The Walsh test on the products of all signs in [Theorem 4](STAR.md#quantum-sources) alone cannot supply that premise.

## A sharp guarantee for any finite menu

Allow arbitrary finite settings and outcome alphabets. At site i let $s_i$ be a deterministic strategy giving one permitted answer $s_i(z)$ at each setting z. Define

```math
U_i(s_i)=\min_z p_i(s_i(z)\mid z),\qquad \alpha_i=\min_{z,a:\,p_i(a\mid z)>0} \frac{p_i(a\mid z)}{\sum_{s_i:\,s_i(z)=a}U_i(s_i)}.
```

The denominator is positive because every positive cell extends to a strategy using only positive cells. It is at least the numerator. Indeed the product distribution of the answers at all settings is one coupling of the marginals and its mass at each strategy is at most $U_i$. Thus $0\lt \alpha_i\le1$.

**Theorem.** For the given marginals the largest success rate at which one fixed set of independent outer strategy distributions suffices for every table satisfying 1 and 2 is

```math
\boxed{\eta_{\rm fixed}=\prod_i\alpha_i .}
```

Two possible report labels before erasure suffice for the upper bound. It still applies when the targets are restricted to independent quantum sources admitting a shared-local model. The competing simulator keeps its outer response functions as well as its source laws fixed. Specifying the distribution of the whole deterministic strategy at each site includes local random coins. The relay is free to depend on the target.

**Construct the sources.** Reserve mass $\alpha_i U_i(s_i)$ at each strategy. At every setting and outcome the sum reserved is at most its marginal. Subtract the reserved sums. Each setting at i has the same residual total $t_i$. When $t_i\gt 0$, divide those residual marginals by $t_i$, couple them independently and add that distribution with weight $t_i$. Skip the addition at zero. This gives a distribution $q_i$ with the right marginals and $q_i\ge\alpha_i U_i$ simultaneously.

**Construct the relay.** Refine a shared-local model of P to deterministic outer strategies by sampling any local responses in advance. Let $\mu_b(s)$ be the joint weight of the strategy tuple $s=(s_1,\ldots,s_n)$ and label b. Thus summing over all strategies answering $a$ at $x$ gives $P(a,b\mid x)$. A strategy tuple must be counted at every setting tuple where its prescribed answers are compared. Hence

```math
\sum_b\mu_b(s) \le\min_x \prod_i p_i(s_i(x_i)\mid x_i) =\prod_i U_i(s_i).
```

The equality uses the freedom to choose all settings separately. Draw strategies independently from the fixed $q_i$. Report b with probability $\eta\mu_b(s)/\prod_i q_i(s_i)$ and fail with the remaining probability. The inequality proves feasibility for $\eta\le\prod_i\alpha_i$. On a zero denominator the tuple has no target mass and can always be assigned failure. Summation gives every successful entry. Subtract them from the product outer table to get the failure entries.

**Why a fixed choice has a limit.** Take any fixed priors $q_i$ matching the marginals. At each site select a strategy $s_i$ of positive $U_i$ minimizing $q_i/U_i$. Its ratio cannot exceed $\alpha_i$, by summing the cell inequalities at a minimizing setting and outcome in the definition of $\alpha_i$.

Construct a target using fresh independent sources. At each site put mass $U_i(s_i)$ on that selected strategy and fill out the remaining marginals as before. At least one cell of the selected strategy is exhausted, so the residual distribution adds no further mass there. The relay reports a hit exactly when all selected strategies occur together. Otherwise it reports a miss. This target can use classical registers copied to the source recipients and thus also has an independent quantum realization.

On a hit every outcome at every setting is fixed. A simulator producing the complete table can report a hit only on the selected tuple. Indeed any positive weight on a different response would give a forbidden hit at some setting. Therefore

```math
\eta\prod_i U_i(s_i)\le\prod_i q_i(s_i),\qquad \eta\le\prod_i\alpha_i.
```

The target was chosen after fixing the simulator's priors. In fact this target by itself admits independent sources even at rate one. The proof makes no upper-bound claim for simulators that see the whole target before choosing their priors.

## Settings, bias and a rare outcome

With $m_i$ settings and exactly $d_i$ supported answers at every setting of i, each positive cell belongs to $d_i^{m_i-1}$ positive strategies. Each such strategy has capacity at most the cell probability. For the smallest positive cell they all have exactly that capacity. Thus $\alpha_i=d_i^{1-m_i}$. The two-setting binary formula follows. With a deterministic setting and one binary setting the factor is one. The formula also explains why a positive bound for fixed finite menus is compatible with [vanishing rates as the menus grow](SETTINGS.md).

**Control.** Take two binary laboratories. Charlie answers the same fair bit at both settings. Conditional on that bit, Alice's two possible answers have the following shared-randomness distribution, for $0\lt \delta\lt 1/4$.

| Charlie's strategy | Alice 00 | Alice 01 | Alice 10 | Alice 11 |
|---|---:|---:|---:|---:|
| 00 | $\delta$ | 0 | 0 | $1-\delta$ |
| 11 | 0 | $\delta$ | $\delta$ | $1-2\delta$ |

The relay reports the entire tuple. Alice answers zero with probability $\delta$ at either setting in either row. The two observed answers are independent when the report is ignored. This control assumes shared randomness before erasure.

Drawing Alice's two possible answers independently would put only $\delta^2$ on 00. Charlie can put at most $1/2$ on 00. The first entry alone would force $\eta\le\delta$. The fixed construction works at $1/4$ however small $\delta$ is. For this table alone keep Alice's constructed prior and let Charlie use only 00 and 11 equally. This works at $1/2$. No higher rate works because Alice must put at least $\eta\delta$ on each of 00 and 01 to reproduce the corresponding reports, while their sum is $\delta$.

Run **python3 -IBS positive.py** here. The reader checks every setting, outcome, report and failure cell for 120 two-label targets on four menus, as well as the control with $\delta=10^{-6}$. These are finite constructions with supplied sources and settings. A physical test still needs the [independence and detection checks](BILOCAL.md).
