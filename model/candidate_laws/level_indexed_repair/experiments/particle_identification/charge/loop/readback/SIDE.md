# What if the analyzer gets another report?

A detector can be unable to infer the arm and still know the input perfectly. In the [three-launcher experiment](README.md), J's payer is exactly such a report. The ordinary unmarked D receipt carries neither distinction. The difference matters for the [three-mode prediction](../../../photon/gateways/BLIND.md).

## An exact bound with classical side information

Suppose the installed forward test delivers the sharp output $l_i$ or $r_j$ and a classical record $z$ with conditional probabilities $p_{Li}(z)$ or $p_{Rj}(z)$ at fixed exposure. Assume these exhaust the available information and the mode is unchanged conditional on the record. Let $F_j(z)$ be the effects of any analyzer that can use this report. Keep all attempts including losses. Define

$$w_{ij}=\sum_z\min(p_{Li}(z),p_{Rj}(z)),\qquad
D_{\rm shared}=\frac13\sum_{i\ne j} w_{ij}|\langle r_j,l_i\rangle|^2.$$

For uniform labels with errors $e_L,e_R$ on the two arms,

$$\sqrt{D_{\rm shared}}\le\sqrt{e_L}+\sqrt{e_R}.$$

To prove it, for each $i\ne j,z$ multiply the overlap by the square root of the minimum in $w_{ij}$. Split it using $F_j(z)$ and $I-F_j(z)$. For the first part replace the squared weight by its upper bound $p_{Li}(z)$. Cauchy–Schwarz bounds the sum of squares by $\sum_{i,z}p_{Li}(z)\sum_{j\ne i}\langle l_i,F_j(z)l_i\rangle\le3e_L$. For the second part use $p_{Rj}(z)$ and sum over every $i$. Orthogonality within the left triple bounds each inner sum by $\|(I-F_j(z))r_j\|^2\le 1-\langle r_j,F_j(z)r_j\rangle$. The second sum is at most $3e_R$. Take the triangle inequality. The proof stacks across exposures with their sampling weights.

If every cross-label pair has total variation distance at most $\delta$, the lower bound on balanced error retains at least $1-\delta$ of its original value. At $\delta=0.1$ the six-exposure floor remains above 0.5616%. Testing just one decoder for the arm cannot certify this premise.

## Which records actually coincide?

For a deterministic report, $w_{ij}=1$ exactly when the two records coincide. These counts out of the six ordered pairs with **different** inputs use the physical labels in [the replay](score.py). Each comparison holds guide and priority fixed. The three columns consider separate reports available at different events.

| Menu | Y's first handoff | D's first receipt | J's first receipt |
|---|---:|---:|---:|
| Original launches | 0 | 6 | 0 |
| Same launches, bypass | 0 | 6 | 6 |
| 33360908, 33360911, 33360904 | 0 | 6 | 6 |
| Original launches, source and arm bits | 0 | 0 | 0 |

Y discloses the arm. In the first row J discloses the label and has exactly the same payer distribution on both arms, even conditional on each fixed label. A test that only checks arm leakage would miss this. J's reading comes later and cannot be used by D at first arrival. The columns bound only the listed reports. The native experiment measures source choices and receipts. Whether the three sharp modes exist on those flights, whether timing or other records reach an analyzer, and whether the installed exposure acts on that excitation are separate open premises.
