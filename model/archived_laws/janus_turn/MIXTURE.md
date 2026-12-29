# Which memory does a measured turn select?

**Janus Turn · 2a · Observer measurements.** Two instruments match the three sign pairs and give the same total turn rate. They even agree on the joint distribution of each continuing signal and its vote. The maximum entropy instrument under just the sign pairs and total turn fails a further test on the delivered pages. Requiring agreement for mixtures of inputs gives the successful prediction. This is a finite comparison inside an experimental law. The final law remains open.

[Plan](MIXTURE_PLAN.md) · [Reader](mixture.py) · [Counts](mixture.json) · [Checks](test_entropy.py) · [Why sign pairs alone lose the turn](ENTROPY.md)

## Two kinds of triple

Use the notation of the [three-sign table](ENTROPY.md). Take the three request axes distinct and orient the directions $u,q,v$ so that $u\cdot q=q\cdot v=c=1/\sqrt5$. Flip the corresponding signs to keep the signed directions $p,a,b$ unchanged. Then $u\cdot v=\sigma c$ where $\sigma$ is the product of the three original signs of dot products. The magnitude of $D=v\cdot(q\times u)$ is

$$
D_\sigma=\sqrt{2/5+2\sigma/(5\sqrt5)}.
$$

At every entering port the two classes each occur with probability $5/18$ for fresh questions. Of the ten oblique choices for the first request, each leaves eight choices of the last on a different axis from both. The pentagon around the first request splits these eight equally. With a repeated axis the determinant is zero. For a return to the first axis the verdict may still change.

Fix the per-slot setting frequencies and pair margins of [the experiment](ENTROPY.md#which-constraints-select-the-entropy-maximum). Reversal of all three signs at fixed settings pairs each possible triple with its opposite. For each of the four pairs the two probabilities are $(y\pm t)/8$, with $t$ the expected oriented vote at these settings. The four $y$ values, including multiplicity, are

$$
1-2c+k_\sigma,\quad 1-k_\sigma,\quad 1-k_\sigma,\quad 1+2c+k_\sigma,
\qquad k_\sigma=c^2+d^3(\sigma c-c^2).
$$

The sign of the addition follows the observed orientation. The derivative of the negative entropy in $t$ is $L_\sigma(t)$ from the [plan](MIXTURE_PLAN.md), strictly increasing on the interior.

## Keep one total

Fix one more number, the expected signed orientation averaged over all comparison pairs, counting ties as zero. In the actual rule a fair second sign resolves a tie for routing. Its expectation contributes zero. The constraint uses the orientation before that resolution.

The pooled entropy is bounded above by summing the conditional entropies of each pair given its entering direction. To see this, order the authored pairs after their inputs and drop every conditioning variable except that direction. Openings have at most $\ln48$ per page. Fresh questions and independent fair second signs maximize their contributions. With the specified joint frequencies of $(u,q,v)$ and fair incoming sign, the remaining optimization of $H(s,t\mid p,q,v)$ differs from that of $H(w,s,t\mid u,q,v)$ by a constant.

With no mixture condition, settings with a repeated axis maximize entropy by taking zero triple coefficient. Strict concavity gives the same $t_\sigma$ at every occurrence of each distinct class. At the positive hand's total $\eta=\sqrt5/72$ the solution is interior and satisfies

$$
5(t_-+t_+)/18=\eta,\qquad L_-(t_-)=L_+(t_+).
$$

The result is $(0.0549054,0.0568980)$ to the precision shown. It is feasible. In $G$ of the [pair kernel](ENTROPY.md) replace the last term by $t_\sigma\operatorname{sign}[b\cdot(a\times p)]$ for distinct axes, zero otherwise. Use this same kernel independently given the inputs. It has uniform entering directions at each entry by the same rotation and permutation argument as the original. Thus the entropy upper bound is attained.

For each oblique $p,b$, summing over the first signed reply $a$ uses four directions from each distinct class. Reflection through the plane of $p,b$ pairs opposite orientations. Consequently both the probability of $b$ and its joint distribution with the vote depend on $t_-,t_+$ only through their sum. For parallel $p,b$ the term is absent. This preserves the [transition and vote](LOSS.md) including the whole routing history when the first reply is hidden. Each isolated masked test uses fresh first replies whose law given their inputs is unchanged. This argument does not hide the difference from a reader who matches a first reply to its own second reply.

## Add a requirement on mixtures

For each slot, at each fixed $q,v$, require lotteries on $p$ with the same mean to give identical joint verdict probabilities. This requirement concerns the response conditional on $p,q,v$ after averaging over other history. It is an added restriction on preparations. Whether these lotteries are physically indistinguishable is itself a question for the readers.

The three pair marginals leave a free term $st\,C(q,v)\cdot p$ inside the conditional numerator $4\Pr(s,t\mid p,q,v)$. Indeed mixing makes that dependence affine, and the term is odd in $p$. At $p=v$ the middle request may have been oblique. Immediate repeatability alone cannot remove the in-plane part of $C$.

Instead, for oblique $q,v$, let $R$ be the half turn around $q\times v$. It permutes the twelve ports, as the [finite check](test_entropy.py) verifies. Replace $p$ by $Rp$ and both verdicts by their negatives. This preserves the fixed pair terms, mean orientation and entropy, but sends $C$ to $RC$. In the local entropy bound we can average the two tables. By strict concavity any maximizing table has $C=RC$, hence its free term is proportional to $st\,v\cdot(q\times p)$. Parallel $q,v$ force the second verdict by the first.

Each ordered oblique pair now has the same strictly concave objective in its proportionality coefficient and the same linear constraint weight. Averaging the coefficients over slots and oblique pairs therefore maximizes the bound. The specified mean fixes the common coefficient to $d^2\sin(72^\circ)$. This gives

$$
(t_-,t_+)=(0.0427051,0.0690983)
$$

to the precision shown. The actual positive hand realizes this bound. Both optimizations use convex constraints on finite pooled probabilities with fixed setting frequencies. Strict concavity gives uniqueness of the maximizing distribution on these books. It gives no uniqueness of a microscopic sampler. This is a result for the specified constraints and uniform reference. It leaves open their selection for the full OPH entropy premise.

## What the fresh books distinguish

The [independent releases](mixture.json) gave 1,432,418 distinct-axis comparisons plus 1,148,062 repeated-axis comparisons. Each home matched what it received to its own two new pages. The [planned intervals](MIXTURE_PLAN.md) cover all four means simultaneously at 95 percent in the random preparation model. Limits below are rounded outwards.

| Homes | Class | Comparisons | Orientation interval | Interval for $L_\sigma$ |
| ---: | --- | ---: | --- | --- |
| 20 | Negative | 340,301 | [0.03645, 0.04738] | [0.05864, 0.07639] |
| 20 | Positive | 341,119 | [0.06184, 0.07276] | [0.09652, 0.11390] |
| 80 | Negative | 375,070 | [0.03818, 0.04860] | [0.06145, 0.07837] |
| 80 | Positive | 375,928 | [0.06569, 0.07609] | [0.10263, 0.11924] |

The two derivative intervals are disjoint on each screen. Adjusting the single total cannot repair the maximum entropy prediction with just the stated pair margins. The four orientation intervals contain the predictions with the mixture requirement. This tests the implemented flag rule against a specified alternative. It does not show that nature uses the flag rule, or that all mixtures have identical responses on every other question.
