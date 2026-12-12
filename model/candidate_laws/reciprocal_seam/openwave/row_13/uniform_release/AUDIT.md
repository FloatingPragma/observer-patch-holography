# What the two breakup floors establish

**Both charged and neutral launches lie below every disconnected placement that preserves the measured pair products on that placement.** The prepared observer groups persist under the specified free comparisons. A stronger reading, in which the single-site frequencies and the three-group coherence signal suffice to guarantee binding, fails a disconnected control in both classes.

[Independent replay](audit.py) · [Preparation](../uniform_source/DESIGN.md) · [Release calculation](readings.json) · [Neutral census](../neutral_floor/readings.json) · [Positive census](../charged_floor/readings.json) · [Detector bound](../persistent_comparison/README.md)

## What is shared with the production calculation

The audit imports the enrollment and face-chart readers. It uses the same calibrated charge assignments, ordered groups, return tree, impulse schedules and chart. The producer checks the signed native outputs, the full booked sequences and the detector. The audit recalculates work, the all-placement bound and an adverse detector comparison. It does not call the production inverse, search, propagation or visibility functions.

Each observer adds outgoing readings from both ends of its enrolled seams with the local sign. On copies for the diagonal test the observers compare the products $q_iq_j$ of these sums in raw thirds. On different copies for interference, they take two pointer phases and retain the final labels. The two tests need the same source distribution. All reported probabilities and costs are model predictions. These are commissioned operations and ideal meters on release 20261203-electric-seams-v1. The script verifies the Level 1 manifest SHA-256 af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3 and checks the sphere digest against the release receipt.

## A second search over every placement

With $D$ the outward incidence, set $H=(DD^\top+\mathbf1\mathbf1^\top)^{-1}$ and $R_{ij}=H_{ii}+H_{jj}-2H_{ij}$. On balanced charges the additional rank-one term affects only the constant mode. The least field work for each assignment is $q^\top Hq/18$, since the gradient $D^\top Hq$ is orthogonal to every circulation. The positive residual quadratic carries the rest of the above-vacuum work. Expanding the resistance sum and using balance gives

$$
\langle W\rangle \ge -\frac1{18}\sum_{i<j}R_{ij}\langle q_i q_j\rangle .
$$

Use the observed products **at fixed placement**. The bound also applies to mixtures of placements satisfying these moments conditionally. It allows arbitrary phases, magnetic readings and transverse radiation subject to the same positive work calibration. For a product error bounded by $\epsilon_{ij}$, subtract $\sum R_{ij}\epsilon_{ij}/18$ at that placement. Matching products only after averaging over different placements need not control this sum.

Let $r(T)$ sum the three resistances inside triple $T$ and let $r_9$ sum all 36 pairs in the nine. The neutral floor at fixed placement is $(8\sum_T r(T)+r_9)/162$. The positive floor is $(\sum_T r(T)+3\sum_iR_{iP})/54$, with the last sum over the nine, and P the compensating probe. These follow from the [pair products](../uniform_source/readings.json). The occupied nine must be connected among themselves. Paths through P or any empty observer cannot join them in this test.

Round the resistance down in units of $10^{-8}$. Give each neutral candidate triple a score $18r(T)$ plus the six smallest sums of resistances from an outside vertex to that triple. The three scores together bound twice the neutral numerator from below. Each between-group pair would appear twice if the actual six other vertices were used. In the positive class give each triple $2r(T)+6\sum_{i\in T}R_{iP}$ and repeat for every P. A triple containing P receives a prohibitive diagonal entry. The compensating neutral probe can be any remaining owner. All finite arithmetic stays inside the verified integer range.

Sort the scores. Reject a triple if even two copies of the cheapest score cannot complete it under the limit. Enumerate the remaining disjoint triples in increasing score order, bounding each completion by the least remaining score. For the neutral case replace the six cheapest outside sums with the actual cross sums on the surviving placements. Refine the remaining 235 neutral and four positive placements with rational arithmetic. The search limits of 0.61 and 0.601 exceed both minima in their respective classes, which certifies the discarded region. No restriction of search to a path, shape or neighbourhood is needed.

| Sector | Least connected gradient | Least disconnected gradient | Released mean work | Margin after release |
|---|---:|---:|---:|---:|
| Neutral | 0.580543194411 | 0.596655632450 | 0.580543298932 | >0.01611233 |
| Positive | 0.593015593348 | 0.600238532606 | 0.593015690972 | >0.00722284 |

## Does the release actually reach the certified range?

I recomputed the response in face coordinates. For the return paths $J$ from the marked owners to 37 use $X=(C^\top C+\mathbf1\mathbf1^\top)^{-1}C^\top J$. The displacement transverse to the gradient is $CX$. The opening and final columns contribute their difference at the central operation. The signed impulses add directly to the face coefficients $Y$ of $CY$. Each scheduled field comparison updates the flux and then $Y$ by the [independent recurrence](../gradient_release/audit.md#independent-check).

The four placement and charge combinations give 324 histories. The exact release means agree with the producer, as do the values omitting all impulses. The largest residual norm over these launches is below 0.001746, within the 0.05 tolerance of the fixed detector. Interchanging 7 and 9 raises the neutral result to 0.601603614463 and the positive result to 0.749429266122. Omitting the programme also exceeds the relevant floor in both classes.

On each observer's continuing c3 programme the free step preserves the divergence and above-vacuum work. Every available primary operation on the singles and vacancies is quiet. Therefore the same inequalities hold after any specified number of free comparisons. The [fixed visibility test](../persistent_comparison/README.md) uses c4 and c5, predictable phases on repeated preparations, no intervening copy of the labels, and the calibrated residual bound. The enrolment, signed source and preparation word are supplied. Their booking count gives no elapsed time or formation probability.

## Control with the same single-owner frequencies and three-way coherence

A detached coherent endpoint can be cheaper **if the joint statistics change**. Use the following ordered triples and probes.

| Class | Triples | Probe |
|---|---|---:|
| Neutral | (9,37,78), (10,36,74), (6,7,20) | 39 |
| Positive | (37,39,78), (6,7,20), (8,10,11) | 9 |

Let $w=(j_A,j_B,j_C,m)$ specify the three weak positions within the groups and the minority group. Let $h(w)$ be the gradient work of that assignment. Use uniform averages to form

$$
z(w)=h(w)+2\langle h\mid m\rangle-\sum_{i=A,B,C}\langle h\mid m,j_i\rangle,
\qquad p(w)=\frac{1-(4/5)z(w)/\max z}{81}.
$$

The replay verifies positivity and $\Pr(m,j_i)=1/9$ for each pair of values. This retains each regional charge, every single-owner distribution even given the minority, and all within-region and probe pair products. It changes products between regions. Use coherent amplitudes of modulus $\sqrt{p(w)/48}$ with the original colour signs and minority phases. This is a deliberately chosen comparison of endpoints. It supplies the amplitudes and a gradient vacuum independently. It makes no claim that the release programme can reach this endpoint, or that the cost of the intervening work is small.

For every allowed transposition the 48 signed colour words pair bijectively. A change in exactly one coordinate of $w$ identifies one such transposition. Its two directed terms together contribute $2\sqrt{p(w)p(w')}$ times their translated overlap modulus. For a path shift $d$ use $x$ solving $C^\top Cx=C^\top d$ with area-weighted sum zero. In the [overlap bound](../persistent_comparison/README.md#why-the-bounds-hold-for-every-recorded-wait) put $a=\|Cx\|^2$, $b=x^\top A x$. The audit bounds each visibility below by

$$
\max\left(0,1-\left[\sqrt{\sqrt{a(b+a/27)}/72}+1/30\right]^2\right).
$$

This uses the weaker inequality $\exp(-y)\ge1-y$, exact positive pivots for the two spectral bounds and outward rational square-root rounding. Even allowing the full 1/20 residual norm per history adds at most $1/7200$ to the mean work.

| Class | Gradient work | Least within-group score | Weak-pair sum | Combined score | Largest change to a between-group product |
|---|---:|---:|---:|---:|---:|
| Neutral | 0.579176076020 | >0.56523 | >1.67452 | >7.21515 | 0.493481 |
| Positive | 0.591717243710 | >0.58202 | >1.70571 | >7.26273 | 0.169476 |

Both disconnected controls clear the independent-split ceiling of seven and the weak ceiling of one. Both cost less than the corresponding connected minimum on the original product records. Thus neither the individual tags nor these coherence inequalities alone imply the required product records. The observers can distinguish the controls by comparing their cross-region products.

## Scope of the two rows

[OW-12 and OW-13](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion) permit routes stated in observer readings under the [maintainers' clarification](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690). The signed fractions and whole exterior sums are established here with the declared electric response. The [separate calibration tests](../gradient_release/audit.md#reading-against-the-benchmark) do not select the coupling independently on every allowed source. The charged and neutral preparations do have persistent three-group readings and a genuine static threshold for the specified sectors. The calibrated occupations, coherent filtering, location choices and circulation schedules are supplied. An unrestricted breakup statement would have to justify the moment restriction on the relevant fragment channels or price the others. The tests distinguish the two charge patterns but do not distinguish the light flavours from the other members of the same charge classes. They do not warrant a full-credit filing or a change in the official score.

Run from the repository root, using the release observations directory for ARCHIVE.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_release.audit --archive "$ARCHIVE"
~~~
