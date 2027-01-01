# Four work surveys at one volume

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** How should 33 count a report from a branch that receives an advance? We use the advance per completed turn at the end of that branch. This predicts all seven contact frequencies at 33 from each of five measured work panels. The first four panels have the same volume. They fix the counting rule up to normalization among eight possible multiplicative biases held fixed across panels. A rival that fits the first three volume and pair totals misses the fourth determinant by **0.0003794192**.

Each panel comes from four direct purchases. On those measurements the change of conditional entropy per unit of ellipsoid surface differs between successive intervals. The balance with the integral of squared supporting distances holds throughout. We have no independent physical area measurement to select either quantity.

[Signed purchase suffixes](advance.gz) · [Offers and replay](advance.py) · [Report protocol](MASKS.md) · [Source books](../source/README.md) · [Law](../../../../SPEC.md)

## What the observers compare

Use level-indexed repair v0.1. The final law has not been found. Retain the seventeen workers of the Level 2 release with seed 1492 and a deposit of 14 million at 58. Keep one resident per worker, blank labels and collector 136. Use both incoming priorities and both independent traversal orders. Keep the two measurements separate.

1. On the original release, match 284,397 cleared entrances after 4,096 at 56 by directed payment ordinal. Each carries the [net expenditure on 58's book](../source/README.md#the-source-comparison), totalling 13,298,592 units. Before the next entrance 33 reports its last door $J$. Let $Y$ contain the neighbours among 96, 38 and 0 that last paid 33. Write $m$ for the three bits reporting whether 1, 37 and 7 last paid their own parents 64, 38 and 0 respectively. These are retrospective comparisons. Each receipt advances only its recipient's clock.
2. After settlement, on separate copies, make the [listed advances](advance.py) to 33, 96, 38, 0 and the three leaves. Count complete turns of three issues on each book. Each leaf divides its advance by its own turn count to get $\gamma$. Read three ratios on the first purchase of each group and test the remaining three. The four independent vectors of grants at the centre and neighbours and the corresponding turns give the entire four by four work response $W$. Keep the three leaf ratios fixed within the group. The leaf inputs are supplied and accounted for separately.

All twenty purchases restored the starting doors, with every internal payment matched. With one unit removed at 33 from A's second purchase, 33 and 0 each end two doors past their start. The books retain all the issues and receipts in either case.

## Which reports count?

For a leaf with $t$ turns the parent paid $(3-\gamma)t$ units and received $t$ back. Its effective response is $s=1/(3-\gamma)$. We use $0\le\gamma<2$. Give the parent door weight one and each collector door **$1-\gamma/2$**. Multiply the three factors for the reported doors, then multiply by 58's expenditure. This is a specified comparison on the original books. It can be counted in integers by clearing denominators.

Here is why the same ratio appears. In a branch considered separately, the fraction pointing to the parent is the parent weight divided by the total door weight. At a leaf, requiring agreement with $s$ fixes the sum of the collector weights to $2-\gamma$. We treat the two collectors equally. At an internal worker, each child pointing back forbids the door to that child. Counting legal lists gives the recursion $r=1/(3-\sum r_{\rm child})$. Balancing turns with no grant at that worker gives exactly this recursion too. The [source count](../source/README.md#why-it-works) already includes the four feeding sites in its marginal. All three leaf reports are in that marginal.

In particular write $s_1,s_{37},s_7$ for the three responses, $h=1/(3-s_1)$ at 64 and $j=1/(8/3-h)$ at 129. The effective responses in the order 96, 38, 0 are
$$
 r=\left(\frac1{3-j},\ \frac1{3-144/329-s_{37}},\ \frac1{3-s_7}\right).
$$
The passive contribution $144/329$ at 38 is the [measured return from 35](../source/README.md#independent-work-test). With $x_i=r_i/(1-r_i)$ the [joint law and work formulas](MASKS.md#1-three-questions-at-a-cut) now apply directly. The replay tests the sixteen work entries, all twelve allowed $J,Y$ frequencies and all seven contact minors. Using unfiltered counts instead misses all seven contacts in every group.

| Group | Advances per turn at 1, 37, 7 | $Q$ from the three pair contacts | $V$ from the triple | Work surface |
|---|---|---|---|---|
| A | $5/6,10/19,31/16$ | $160796/146695$ | $1/5$ | 7.5518773725 |
| B | $1,367/232,6/5$ | $45481/41345$ | $1/5$ | 7.5621214130 |
| C | $0,67/38,5/61$ | $70740659/64011385$ | $1/5$ | 7.5754312360 |
| D | $1/3,13/20,23/12$ | $1416191/1292065$ | $1/5$ | 7.5517288123 |
| E | $1,0,0$ | $2666611/2734048$ | $448449/2734048$ | Outside the comparison |

E has a direct test with no fractional leaf factors. Drop every entrance at which 1 last used one specified collector door. Either choice gives the same twelve counts and **8,202,144** retained units. This interchangeability for these readings leaves the relative price of the two individual collector labels undetermined.

## What distinguishes alternative rules?

Allow any positive weights on the eight classes $m$, including correlations. Each observable gives a row of eight counts before weighting. Its expectation is the weighted sum divided by the weighted mass. Fixing mass gives the following exact ranks, including the mass row.

| Measurements on one group | Rank |
|---|---:|
| $Q,V$ | 3 |
| All seven contacts at 33 | 5 |
| The entire $J,Y$ table | 7 |
| That table and any one leaf's parent frequency | 8 |
| Three single contacts at 33, three leaf parent frequencies, any one pair or the triple | 8 |

The last line is minimal by dimension for scalar expectations. Even the full table has a positive rival. In bit order 1, 2, 4 for leaves 1, 37, 7, add a sufficiently small multiple of
$$
 (-1850,6105,10280,-33924,7400,-24420,-41120,135696)
$$
to the eight weights in order 0 through 7. Every $J,Y$ count stays fixed. Each leaf frequency changes.

The independent leaf prediction uses the diagonal work $W_{pp}$ at its parent $p$,
$$
 \Pr(\text{leaf last paid }p)=s-s(1-s)W_{pp}.
$$
To see this, use the full work matrix before eliminating branches. Its inverse has the door weight sums on the diagonal and $-1$ on internal links. The determinant of that inverse counts weighted legal lists by inclusion and exclusion of mutual pairs, since a tree has no longer simple cycles. Differentiating that count in the combined collector weight gives collector probability $(2-\gamma)W_{\ell\ell}$. Elimination gives $W_{\ell\ell}=s+s^2 W_{pp}$, proving the formula. At 64 obtain the diagonal by the same recursion twice from 96. The three predicted frequencies agree separately in each group.

Now allow the proposed price $w_g(m)$ at each setting $g$ to carry an arbitrary **common multiplicative bias** $b(m)$. If $R$ is a count row, $M$ the mass row and $z_g$ the work prediction, the constraint on $b$ has coefficients
$$
 w_g(m)\big[R(m)-z_g M(m)\big].
$$
Using just $Q,V$ the ranks for A, AB, ABC and ABCD are **2, 4, 6 and 7**. The constant vector always works. D therefore eliminates the last ambiguity up to overall scale. For a direct control set entries 6 and 7 of a null vector for ABC to zero and one, solve for entries 0 through 5, then divide by twice its largest absolute entry and add one to each coordinate. All factors are between $1/2$ and $3/2$. On D this rival predicts $Q$ too high by 0.0011989983 and $V$ too high by 0.0003794192. Using all seven contacts, any two of the five settings suffice.

These tests determine which weights reconcile the specified comparisons. A weighting that changes freely across settings or depends on earlier history has additional degrees of freedom. The tests do not establish which comparisons a freely operating detector will make.

## Which changes are actual purchases?

Every rational triple of advances per turn in $[0,2)$ is realizable by integer offers in the finite rule, allowing sufficient capacity. Let $K$ be the full weighted inverse response above. It is the internal graph Laplacian plus the positive or zero remaining collector weights, with at least one positive. Its quadratic form is positive definite. For each unit input at a panel site, $Kt=e_i$ has strictly positive rational solution by the minimum principle and connectivity. Multiply through to make the input, all turns and all three extra leaf grants $\gamma_\ell t_\ell$ integral. Those extra grants restore the actual three-door balance. The four columns give independent purchases.

To prove that the planned turns occur, start from the settled release. Every worker has issued and following the last doors leads to the collector, checked on both books. The planned complete turns end with those same doors. No worker can issue beyond its plan first. Even with all planned incoming payments it would then spend its resident unit. Suppose clearing ends short. The remaining planned issues and receipts balance at every worker, so none of the remaining issues lead to the collector. Each worker with issues remaining has its final planned door pointing to another such worker. This contradicts the verified last doors. The argument uses local issue order and matched payments. Increasing the offer sizes may exceed the storage of a given implementation.

This gives two-sided changes with exactly $V=1/5$. At A, B or D fix one odds value $a$, vary another $b$ by a small rational step, and set the third to
$$
 \frac{3+2(a+b)-4ab}{4(a+b)-2}.
$$
Indeed $4\sum_{i<j}x_ix_j=3+2\sum_i x_i$ is the volume constraint. The response formulas invert by rational operations with all advances strictly inside the allowed range at these references. The three odds are distinct, so the sum of odds changes to first order and so does $Q$. Holding each of the three in turn gives different tangent directions. The replay checks both signs at A with step $10^{-6}$ by arithmetic. Only the listed offers were run. Derivatives refer to the smooth extension of these rational comparisons. A real detector would still need a reason to choose this protocol.

## Which area gives one gain?

By [the conditional entropy calculation](MASKS.md#3-the-common-first-variation) applied to these weighted lists,
$$
 H(J\mid Y)=\ln3-Q\ln(3/2)+V\ln(9/8).
$$
A change of $Q$ at fixed $V$ therefore fixes the entropy change in nats. For the ellipsoid surface the finite ratio $-\Delta H/\Delta A$ is **0.1548260954** from A to B and **0.1550574393** from B to C. D lies just below A in area and gives **0.1547240331** from D to A. Thus no single coefficient balances those finite changes. The local stationarity coefficient $\ln(3/2)/A_Q$ also differs, from 0.1547254920 at A to 0.1549267043 at B. It applies to every fixed-volume direction at that reference.

The [integral of squared supporting distances](MASKS.md#6-a-common-area-integral-and-a-correction-one-can-test) instead equals $4\pi(1+Q-V)/3$ and gives a common coefficient $3\ln(3/2)/(4\pi)$. Neither choice has yet been tied to independent ranges, quantum entropy or a gravitational response.

All decimals are rounded down within $10^{-10}$. For the [work area integral](../price.py) with signed coefficients $r_j$ of $1-\sum r_j z^j$, replace $r_j$ by $|r_j|$ in the binomial expansion to majorize absolute coefficients. At $z=4/3$ the majorant for the inverse power $3/2$ is below $8^{3/2}<23$ on each tested panel A through D. The positive moments decrease. Hence the omitted tail from index 160 is bounded in either direction by $23(3/4)^{160}$ times the initial moment, before the common prefactor.

Run `python3 -IBS advance.py`. In the model environment `python3 -IB advance.py --acquire` repeats both traversals per priority and checks the uncompressed bytes.
