# Which facts can both observers retrieve with certainty?

**2a and 2b · [PC-010417](https://openrsi.foundation/openrsi-physics/commons/p/PC-010417/) · opening 1486.** Two receivers hear the same experiment. After 138 receipts each, anyone who can consult both reports can predict **every remaining payer** on both books. Each receiver separately can give the same label in a classification with 1,997 classes. Full independent agreement on the 2,080 possible continuations takes 209 receipts at 38 and 197 at 21.

**Conditional on the retrieval criterion.** Following [Qian's OpenRSI argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/9583), call an answer a fact for a reader when that reader can recover it with certainty through the stated access to preserved records. We use the [earlier OPH graph test](../../switch/transit/intake/parts/README.md). The general background includes [distinguishable records](https://arxiv.org/abs/1312.6588) and [perturbations preserving measurement marginals](https://arxiv.org/abs/1711.04804). The new results here are the exact lengths, a four-preparation control and the particular extra receipt needed on this law. We assume classical report access. These conclusions do not decide what counts as a fact for an outside observer treating the interaction coherently.

## A joint answer and a shared answer

Use the [single-meter preparation](SINGLE.md) after any cleared two-donor exposure. Each meter starts its report at the supplied start of the fixed 1,000-unit test. For each local receipt write one if paid by the other meter and zero otherwise. Keep the first i bits at 38 and k at 21. There are no dates or indications of which purchases reached neither observer. A prefix means a number of local receipts and has no simultaneous interpretation across stations.

Two preparations count as the same case when both completed payer reports agree. All cases are reachable from either launch. The [finite replay](facts.py) enumerates exactly 2,080 cases by extending every reachable clearance by either purchase and recording both complete responses. No probability of choosing a case is needed.

**Exactly four minimal pairs $(i,k)$ allow the joint reader to identify the case.** A pair works if and only if it dominates at least one of

$$
 (0,197),\qquad(138,132),\qquad(144,79),\qquad(209,0).
$$

For each i group the records by the first i bits at 38. In each group sort the complete 21 words. A pair with the longest common prefix occurs among neighbours, since all words with the same prefix form an interval. One more than that longest length over the groups is the minimum k. Use zero if all groups are singletons. The replay checks every i through 209. This proves the minimum **equal** budget of 138 receipts each. It also proves that the smallest *total* is 197 when one report may be empty.

For **independent agreement** make a graph with one vertex per distinct report on each side and an edge for each possible pair. Any single answer computed locally at either end must agree along every edge, hence throughout each connected component. Each receiver can identify that component. This characterizes all shared answers including those kept by the joint reader. The replay counts components by joining the ends of every edge.

| i at 38 | k at 21 | Local classes at 38 | Local classes at 21 | Joint classes | Shared classes |
|---:|---:|---:|---:|---:|---:|
| 17 | 17 | 119 | 90 | 417 | 1 |
| 18 | 18 | 148 | 112 | 492 | 4 |
| 137 | 137 | 2,046 | 2,027 | 2,079 | 1,994 |
| 138 | 132 | 2,050 | 2,007 | 2,080 | 1,977 |
| 138 | 138 | 2,050 | 2,027 | 2,080 | 1,997 |
| 144 | 79 | 2,059 | 1,575 | 2,080 | 1,555 |
| 145 | 79 | 2,062 | 1,575 | 2,080 | 1,557 |
| 209 | 197 | 2,080 | 2,080 | 2,080 | 2,080 |

A longer prefix can always be shortened. Thus 18 is the first equal budget with **any** nonconstant shared fact.

## One more payer removes a prediction ambiguity

What if separate observers send distributions of reports without the trial matches? At $(144,79)$ there is exactly one independent ambiguity. On command zero buy the listed amounts at 3 first, then 10, clearing after each unit. Run the same test. Letters name distinct prefixes on their respective sides.

| Amounts at (3,10) | First 144 at 38 | First 79 at 21 | Payer bit 145 at 38 | Payer bit 102 at 21 |
|---|---|---|---:|---:|
| (9,13) | A | C | 1 | 1 |
| (29,0) | B | D | 0 | 0 |
| (31,1) | B | C | 1 | 0 |
| (8,48) | A | D | 0 | 1 |

Choose the first two rows with equal weights or the last two with equal weights. **The separate prefix distributions coincide. The next indicated bits agree with certainty on the first menu and disagree with certainty on the second.** This comparison uses the actual payer rule. The menu weights are supplied. Separate estimates cannot guarantee error below 1/2 in the agreement probability, attained by the constant estimate 1/2. The first 101 bits at 21 still give the same split on this square.

Here is the complete ambiguity calculation. Give each edge an unknown probability. The two local distributions specify the incident sum at every vertex. A leaf fixes its edge. Subtract it and repeat. For these reports the only edges left are the four in the table. Their differences between two solutions alternate $+t,+t,-t,-t$ in table order. At $(145,79)$ or $(144,102)$ no cycle survives and all edge weights are determined. Reading receipt 145 **as part of the prefix** at 38 suffices. Its unconditioned frequency by itself is identical on the two menus.

The argument also applies entry by entry if a supplied probe is measured, with tomographically complete statistics conditional on each local report. Give each edge its subnormalized positive operator. Leaf removal recovers all joint forecasts on a forest. On the square each occurrence of t can instead be the same traceless Hermitian operator if edge probabilities are known. For example use uniform weights on the four cases and assign opposite orthogonal qubit preparations to the two diagonals. Exchanging them preserves every local conditional prediction and reverses a sharp joint prediction. This extension assumes a stored probe and a common quantum measurement model. The payer comparison needs neither.

Run **python3 -IBS facts.py** here. The menu and thresholds are deductions from the finite rule. The [native follow-up](PROBES.md) checks that rule on a distinct family of exposures.
