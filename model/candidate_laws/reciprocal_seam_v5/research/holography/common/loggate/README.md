# The minimal entropy proof on a recorded v5 contact

**2a · What closes.** A fair repair and a report of the incoming loads and charges give an exact entropy balance. Its surface term is a conditional log probability measured by observers. For a specified probe on the 15-home panel, the same entropy gain also implies a strictly smaller [finite-depth exit survey](../contraction/README.md). Both results have controls that fail.

**2b · Gravity.** Replacing the log probability by proper area is a separate, falsifiable equality. The [two matched balls](rim/README.md) admit opposite proper responses while preserving all the designated home clocks, null dates and causal comparisons. They also give a rate prediction for a new clock. No value of $G$ or measured proper curvature enters the successful tests.

[Proof in Lean](Gate.lean) · [Public comparisons](response.json) · [Reader](balance.py) · [Seven deposited runs](archives/README.md) · [Completion count](../stationarity/README.md) · [Transmission test](../area/README.md)

## Two observations and one equality

Consider an active primary comparison with a blank entering field. Ask the two homes to record the following at the same matched visit.

1. Before the repair, could it transfer electric charge? Write $R=1$ for a strict pair, or for loads differing by one with unequal charges.
2. Afterward, did it transfer charge? Write $J=1$ if the first charge changed. The opposite endpoint must report the opposite signed change.

Under the [v5 primary rule](../../../../SPEC.md#primary), conditional on the earlier history, $J=0$ off $R$. With $R=1$, the two answers have probability $1/2$ each. On a strict input the two orientations contribute equally after recording. On an eligible odd input the two placements contribute equally. The [49-input check](balance.py) finds 18 eligible and 31 ineligible ordered inputs. No prior probability of the opening is needed. The choice of which comparisons enter must preserve this balance. In particular it may be made before the draw. Conditioning on a later outcome requires a new check.

Let $q_j=\Pr(J=j)>0$ and $m_j=\Pr(R=1\mid J=j)$ in this reference ensemble. Fix these conditional readings for the variation. The fair gate gives
$$
 q_0m_0=q_1m_1=c>0,\qquad a_j=-\ln m_j=\ln q_j-\ln c .
$$
Therefore for every normalized reweighting $p$ of the two outcomes, preserving the conditional records,
$$
 \boxed{H(p)+\sum_j p_j a_j=-\ln c-D(p\Vert q).}
$$
Here $H$ is Shannon entropy of the compared transfer flag in nats. Expand the right side to prove the equality. Relative entropy has its minimum at $p=q$, so $\delta H+\delta\langle a\rangle=0$ for **every** two-sided reweighting at $q$. A finite entropy gain from this reference entails a loss of the log term of at least the gain. It need not be infinitesimal. Identical algebra applies to any finite report $j$ and independently specified event with constant joint mass $c$.

The [Lean identities](Gate.lean) check the signed equation and its residual. An unbalanced experiment has residual $\ln[\Pr(R,0)/\Pr(R,1)]$ per unit transfer. Changing the eligible coin to three stays per exchange gives $\ln 3$. If the whole opening changes and $m_j$ is recalculated as $q$ changes, the sum along that family equals $-\ln c(q)$ and need not be stationary. The proof concerns reweighting observed outcomes with fixed conditional records. Selecting those outcomes retrospectively does not cause the incoming loads to change.

## Test on public records

Use sharp shot 0 of `20261216-v5-r13952-02`, Level 202 manifest `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [complete seven-run census](archives/README.md) includes 414,327,605 active comparisons. The Level 202 internal core alone has 384,942,354 active comparisons. The eligible counts are 62,201,649 zeros and 62,204,405 transfers. The signed residual is **−0.00004431 nats**, within the simultaneous 99% fair-draw allowance of ±0.00088270. Using unequal loads alone gives +0.39838 nats and fails. The deposited seed is deterministic. The statistical band checks the fresh-draw interpretation, while the identity follows from the specified rule. Other outcomes within a depth-selected stratum can change the calibration. See the [controls](archives/balance.json).

## Transfer to a volume measurement on the matched panel

On the [15-home opening](../consensus/README.md) group the 432 admissible signed profiles by the other 15 links. Link 11, from 790 to 796, admits both outcomes in exactly **98** groups. Short names add 1597150000. This grouping uses later records, so we check the equal joint masses again by exact enumeration in every group. At the comparison, the first load is 1. The second load is 2 on every $J=1$ outcome and on all but one public completion of $J=0$. Thus 796's own **incoming** report is sufficient for eligibility here. Using its terminal load changes the experiment.

| Public completions for $J=0,1$ | Pairs | $m_0,m_1$ | $\partial H/\partial p_1$ at reference |
|---|---:|---|---:|
| 4, 3 | 14 | $3/4,1$ | $\ln(4/3)$ |
| 3, 2 | 43 | $2/3,1$ | $\ln(3/2)$ |
| 2, 1 | 41 | $1/2,1$ | $\ln 2$ |

For either field choice the final load readings of homes **outside** the two- and three-home balls distinguish all those completions. All public completions within a pair have the same reference weight. The [four-word study](../stationarity/README.md) keeps the independent branch $B$ as well. Its log term $\ln d_j$ differs from $a_j$ by a common constant on that cell. Use either term once. The eight-home cut at observer 0 requires the additional reported load for full distinction.

Write $\beta_n=V_n(0)-V_n(1)>0$ for the exit survey with the registered −4 probe. At the reference, for all $n\ge1$,
$$
 \boxed{\delta V_n=-\frac{\beta_n}{\ln(m_1/m_0)}\,\delta H.}
$$
Indeed, the mean at a fixed horizon is affine in the fraction of $J=1$ preparations. The coefficient $\beta_n$ comes from the independent exit comparison, and $m_j$ from the eligibility measurements. [All 98 pairs](response.json) have the stated sign. On the archive cell at observer 0 this gives $-0.02594186594$ effective sites per nat at depth two. The measured transmission drop at depth one is the same for all 98 pairs, despite three different entropy slopes. A single linear conversion of that transmission to entropy fails on 84 pairs when calibrated on the archive cell.

## Minimal link to the Einstein tower

**Register check.** The identity below uses the transfer flag. [Keeping the incident load reports](../nesting/README.md) can reverse the entropy derivative. The [matched intervention](../nesting/volume/README.md) increases local exchange while every signed field stays equally likely as before. Use the [regional correction](../nesting/transfer/README.md) when applying this binary balance.

For one fixed-volume tangent the precise remaining identification is
$$
 \eta(A_0-A_1)=\ln(m_1/m_0),\qquad \eta>0.
$$
An additive background is immaterial. If $|a_j-\eta A_j-b|\le e_j$, then $|\partial H/\partial p_1+\eta(A_1-A_0)|\le e_0+e_1$. For free volume variation use the extra volume term of the OPH [capacity theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean). To close the tensor statement, [`small_ball_tensor_bound`](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175) also requires the same regional entropy variation to read the stress and the same area to read the curvature in the ten probe frames. A charge flag alone does not supply these identifications.

One sufficient physical mechanism would be a calibrated isotropic Poisson pencil of independent lines through a convex region in a flat rest slice. With fixed projected intensity $\lambda$, the mean intersection count is $\lambda A/4$ by [Cauchy's surface area formula](https://arxiv.org/abs/1604.05815). The probability of no intersection is then $\exp(-\lambda A/4)$. If an independently normalized no-hit probability equals $m_j$ up to a common factor, the contrast above follows with $\eta=\lambda/4$. In particular $m_1=1$ cannot literally be the entire no-hit probability of a positive-area body at positive intensity without a background correction. In curved geometry one needs the calibrated ray measure and its errors. No Poisson line identification follows from a fair repair.

[Jacobson](https://arxiv.org/abs/1505.04753) uses fixed-volume vacuum entanglement equilibrium with conformal matter. [Jacobson and Visser](https://arxiv.org/abs/1812.01596) relate area, volume and matter in causal diamonds. [Faulkner and collaborators](https://arxiv.org/abs/1312.7856) derive linearized AdS dynamics with a holographic entropy prescription, and [Harlow](https://arxiv.org/abs/1607.03901) supplies an algebraic area term in a reconstruction code. These results clarify which entropy and geometry must be coupled. They do not identify the conditional v5 reading as proper area. The [rim-clock comparison](rim/README.md) separates these claims directly.

## What survives more general readings?

[Independent calibration](calibration/README.md) uses the signed reports at contacts 7, 9 and 10 to predict the 98 slopes. It also gives a lower bound on the error of additive sharp local instruments. A [joint exterior comparison](joint/README.md) of two matched copies supplies the constant-joint-mass condition on the full 64-word signed rim, or the 32-word flag alphabet with its own test. The second copy is a fixed calibration resource. Preserve the specified conditional detector when varying the word frequencies. A direction with nonzero joint entropy variation and unchanged measured transmission for every tested probe rules out a universal area based solely on the latter measurements.
