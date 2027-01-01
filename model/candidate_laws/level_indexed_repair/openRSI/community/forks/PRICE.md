# What work predicts about a single observer's last door

**2a and 2b · A fixed-volume test.** At each cleared entrance record the last numbered door used at one centre. Measure its Shannon entropy $H$ in nats with no neighbour report supplied. A separate purchase of turns predicts the entire door distribution. At fixed work volume the exchange between $H$ and ellipsoid area involves one further measured response $u$, the number of centre turns per unit bought there. When a neighbouring branch is a leaf, volume fixes $u$.

On level-indexed repair v0.1 the final law has not been found. We test the prediction on the [thirteen-worker release](source/README.md) with the feeder included in the work region, then on two new releases at observer 129 with the feeder outside the survey. The two new measurements agree exactly in volume and differ in area and entropy. The gain in the area test depends on which entropy is measured. This comparison concerns recorded frequencies. A deterministic continued cycle has zero entropy rate.

[Five placements with clock predictions](comparison/README.md) · [The information available at 134](comparison/REPORT.md) · [Which neighbour reports are necessary at 33?](comparison/MASKS.md)

## From closed purchases to the reading

Take a tree with three cyclic doors per worker and the [uniform census of legal last-door lists](THEOREM.md) and [contact identity](../loop/PATHS.md#path-counts-including-mixed-minors). An exact projection of that census suffices. Retain every numbered door, even when two lead to the same collector. Take a centre $c$ with three working neighbours $i$. At closure each new full turn uses each door once. Hence the vector of additional turns from purchases $b$ is $Jb$ with $J=(3I-\mathrm{Adj})^{-1}$, by the signed receipt balances. In a cut survey include all measured payments entering across the cut in $b$.

At each neighbour let $r_i$ be the ratio of turns there to turns at the centre when the branch has no other input. Elimination from the tips gives $r=1/(3-r_1-r_2)$, using zero for a collector slot. Thus $1/3\le r_i<1/2$. This is also the fraction of legal branch lists whose root last paid its parent, by the [turn count](THEOREM.md#counting-on-two-clocks). Put $a_i=1-r_i$ and $u=J_{cc}=1/\sum_i a_i$. In the list count, choosing door $i$ at $c$ excludes a payment back only from $i$. The other two branches can use every legal list. Therefore
$$
 p_i=\Pr(c\text{ last paid }i)=u a_i=J_{cc}-J_{ci}.
$$
These are also net outward currents per unit bought at $c$. The same elimination gives $J_{ij}=r_i\delta_{ij}+u r_i r_j$ on the neighbours. The Gram matrix of the [three work displacements](../../../experiments/tidal_shape/reply_area/three/PLAN.md) consequently obeys
$$
 G_{ij}=(e_i-e_c)^TJ(e_j-e_c)=r_i\delta_{ij}+p_i p_j/u,
 \qquad \boxed{u(I-G)=\operatorname{diag}p-pp^T.}
$$
The right side is the covariance of the three indicators of the recorded door. For a zero-sum change $z$ in its probabilities the curvature of negative entropy is $\sum_i z_i^2/p_i=z^T(I-G)^+z/u$, with $+$ the pseudoinverse. Indeed multiplying $\operatorname{diag}(1/p)z$ by the covariance gives $z$.

Write $V=\det G$, $Q=\mathrm{tr}(\mathrm{cof}\,G)$. The [work ellipsoid](../../../experiments/tidal_shape/reply_area/three/SURFACE.md) has volume $4\pi\sqrt V/3$ and area $A(Q,V)$ with $A_Q>0$, $A_{QQ}<0$. The eigenvalues of $G$ are $1,x,y$ with $x+y=Q-V$, $xy=V$. Taking the trace and the sum of the principal order-two minors in the covariance identity gives
$$
 \alpha=\sum_{i<j}p_i p_j=\frac{u(2+V-Q)}2,
 \qquad \beta=\prod_i p_i=\frac{u^2(1+2V-Q)}3.
$$
Thus three work readings $u,V,Q$ determine the unordered probabilities as the roots of $t^3-t^2+\alpha t-\beta$. The individual net currents assign the labels.

## Can the observers recover direction?

Yes, with three individually labelled **undirected** contact frequencies $g_i$ at a centre. On this tree and census the principal-minor result gives $g_i=G_{ii}$. Write $d_i=1-g_i$. The row sums of $G$ are one, so for distinct $i,j,k$,
$$
h_i=G_{jk}=\tfrac12\sum_l d_l-d_i.
$$
The covariance identity gives $h_i=p_jp_k/u>0$. Thus the three products $h_jh_k$ are proportional to $p_i$, with common factor $\prod_l p_l/u^2$. Normalize these products to obtain the three **directed** probabilities. Then $u=p_jp_k/h_i$ and $r_i=1-p_i/u$. The fraction of cuts on which neighbour $i$ last paid the centre is $g_i-p_i$. This recovers $u$ from the full labelled shape. The two shape invariants $Q,V$ alone discard that information in the general formula.

The checks below compare these predictions with signed directions and work on six panels. The assumptions about sampling matter. The [four-class rival](source/IDENTIFY.md#three-frequencies-suffice-with-local-agreement) illustrates the hazard of inferring an entire distribution from two of the contact frequencies alone. General loops and unconstrained sampling need their own tests.

## Exchange with area and current

Set $P(t)=\prod_i(t+p_i)=t^3+t^2+\alpha t+\beta$. An antiderivative of each log, with $\sum p_i=1$ cancelling the upper limit, gives
$$
 H=-\sum_i p_i\ln p_i=\int_0^\infty\ln\frac{P(t)}{t^3+t^2}\,dt.
$$
Let $J_j=\int_0^\infty t^j/P(t)\,dt$ for $j=0,1$. Both are finite and differentiation is dominated locally at positive $\alpha,\beta$. At fixed $V$,
$$
 dH=-C\,dQ+E\,du,\qquad C=uJ_1/2+u^2J_0/3>0,
 \qquad E=(\alpha J_1+2\beta J_0)/u>0.
$$
A proposed gain $\eta$ satisfies $\dot H+\eta\dot A=0$ precisely when
$$
 \boxed{E\dot u=(C-\eta A_Q)\dot Q.}
$$
In particular a nonzero change in the response $u$ at fixed $Q,V$ would rule out **every** pure area gain for this entropy.

There is a finite ceiling as well. Choose a reference denoted by stars and put $\eta_*=C_*/A_{Q,*}$. For every measured panel at the same $V$,
$$
 H+\eta_* A-(H_*+\eta_* A_*) \le
 \frac{J_{1,*}}2(u-u_*)(2+V-Q)
 +\frac{J_{0,*}}3(u^2-u_*^2)(1+2V-Q).
$$
Apply the log tangent to $P/P_*$, use the area tangent at $Q_*$ and cancel the linear change in $Q$. Equality requires $Q=Q_*$ and $u=u_*$. Thus for $u\le u_*$ this gives a saturated constant ceiling. The [stationarity lemma](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52) applies along every two-sided differentiable path in that domain through the reference.

A single side branch with preserved return gives another test. Substituting $p_i=ua$ in the cubic yields
$$
 V=1-2a+2a^2 u+\frac{3a-2}{3a}(1+2V-Q).
$$
At fixed $V,a$, $du=-\omega(a)dQ$ with $\omega(a)=(2-3a)/(6a^3)$. At a leaf $a=2/3$ and $u=(3+9V)/8$, so the ceiling needs only fixed volume while that leaf is retained. For any fixed branch, if $\dot Q\ne0$, the unique stationary gain is $(C+\omega E)/A_Q$. Two different fixed returns at the same reference require different gains because $\omega$ is strictly decreasing here.

The [earlier entropy given the three neighbour reports](../../../experiments/tidal_shape/reply_area/three/SURFACE.md#a-fixed-gain-and-its-test) has coefficient $\ln(3/2)/A_Q$ on a saturated contact family with nonzero $\dot Q$. The unconditioned price at a leaf is strictly larger. Indeed $P(t)\le(t+1/3)^3$ gives $C\ge3u/4+3u^2/2\ge3/4>\ln(3/2)$. A calibration must specify which records accompany the centre reading.

## One release, four measurements

Use the [source reader](source/read.py) on the same 284,397 entrances at 56 after 4,096. Charge each report its preceding expenditure at 58. A return gives 34 units and a loss 55. This counts the full-tree projected reference exactly. Of the 55 legal feeder lists with a free boundary at 56, 21 end with 45 pointing to 56 by the branch recursion. Those 21 are excluded precisely when 56 last paid 45. The [check](source_price.py) predicts all four histograms from the purchases, then compares both receipt priorities.

| Centre | Last issue counts in numbered order per 13,298,592 units | $H$ | $A$ | $C/A_Q$ |
|---|---|---:|---:|---:|
| 38 | 4,197,465 · 4,976,454 · 4,124,673 | 1.0948991524 | 7.1399622570 | 0.3253994342 |
| 33 | 4,540,800 · 4,104,792 · 4,653,000 | 1.0971736062 | 7.1126017199 | 0.3221997231 |
| 35 | 4,481,328 · 3,983,472 · 4,833,792 | 1.0954945092 | 6.9513749727 | 0.3036399178 |
| 129 | 4,379,040 · 4,670,976 · 4,248,576 | 1.0978229859 | 6.7142774890 | 0.2786279852 |

Each decimal is rounded down within $10^{-10}$. The centres 38, 35 and 129 have leaves 37, 100 and 134 respectively. If each admits a fixed-volume variation keeping its leaf and changing $Q$ to first order, a shared gain in these work units fails. At 33 one can test the same issue without moving the observer. Holding the branch at 0 ($r=3/8$) or at 96 ($r=55/141$) separately gives gains 0.3680597735 and 0.3893918951, under the same nonzero derivative hypothesis. The measured release supplies the coefficients. It has yet to supply these physical variations.

## Equal volume with a live feeder

Keep observer 129 and its neighbours $(64,134,96)$, with 134 a leaf. In each case use level-indexed repair v0.1 Level 2, seed 1492, reversed receipt priority, one resident per retained home, blank labels and both traversals of independent work. Keep all edges among the named homes and direct unused doors to collection. Put the extra budget at the first feeder home only.

| Survey | Core | Feeder into root | Budget | Entrances |
|---|---|---|---:|---:|
| I | 38,37,33,0,7,96,129,134,64,1 | 46→45→56→35→38 | 1,000,000 | 21,960 |
| II | 64,129,134,96,33,38,35,37,56,1,6,3,5,24 | 94→93→68→71→64 | 40,000,000 | 882,388 |

A trip starts with one receipt at the root. Maximize over each initial door, counting one issue for a slot plus the maximum child return length before trying the next. A loss stops the count, as does the payment back to the feeder. Maximum loss and return lengths are $(13,9)$ and $(16,19)$ respectively. These fit the [four-worker clearance check](../paired/feeder.py). Each tree has a single cycle by the [period calculation](THEOREM.md). Read the actual previous issue at 129 and the three neighbour reports on a whole cycle after 4,096 entrances. A contact is marked if either last paid the other. The pair sum counts the marked pairs among the three contacts.

Measure work separately on copies of each settled release. The [offers](price.py) are simultaneous nonnegative integer purchases at the panel and, in I, the root. Check restoration by complete turns at every worker. Taking one unit away from 129 on the first offer breaks restoration in each case. Keep the feeder attached. Count every inbound payment from it as additional funding at the core root. Solve the independent measured input equations for the four rows of response on the panel. This convention prices the **core** per actual entrance. It distinguishes this comparison from the preceding whole-source measurement.

| Survey | Cycle | 129 last issue counts | Pair sum | Triples | $H$ | $A$ | $C/A_Q$ |
|---|---:|---|---:|---:|---:|---:|---:|
| I | 16,784 | 5,520 · 5,888 · 5,376 | 14,576 | 2,256 | 1.0978741194 | 6.7057343562 | 0.2777775670 |
| II | 772,064 | 250,608 · 270,848 · 250,608 | 670,442 | 103,776 | 1.0979308145 | 6.7055302451 | 0.2777534496 |

Both purchases give $V=141/1049$ and $u=552/1049$. The work values $Q=911/1049$ and $335221/386032$ match the measured pair sums divided by the respective cycle. The entropy gain is 0.0000566950 nats, the area drop 0.0002041111 and their ratio 0.2777655079, strictly between the two tangent coefficients. The second panel has equal first and third probabilities. Any smooth two-sided change of the probabilities at this point keeping $V$ and the leaf has $\dot Q=0$. The shape derivative there supplies a tangent ceiling without forcing a unique gain along such a change.

## What changes when 129 hears its neighbours?

On I and II the three undirected counts used to recover the directions above are $(9744,9520,9840)$ and $(450405,437920,450405)$. The same books give a second entropy. For each triple of neighbours' numbered last doors, the replay checks equality of the counts for all allowed doors at 129 and zero for every forbidden one. With $k$ contacts, $k-1$ neighbours point in and there are $4-k$ choices. Hence
$$
H_{\rm given}=\ln3-Q\ln(3/2)+V\ln(9/8).
$$
From I to II at equal $V$, this rises by **0.0000283591** nats, giving a ratio of **0.1389399678** per unit of area lost. The remainder of the unconditional gain is an increase of **0.0000283358** nats in mutual information with the neighbours. This distinguishes two information choices on identical records. The pair measures two finite differences. A physical law would have to specify which information is available at the comparison.

## Checks and scope

Run `python3 -IBS source_price.py` and `python3 -IBS price.py`. The [archive](price.gz) holds the core books, feeder digests and all paid suffixes. In the reference environment `python3 -IB price.py --acquire` checks the native replay byte for byte after decompression.

For the area integral the [earlier series](../../../experiments/tidal_shape/reply_area/three/SURFACE.md#numerical-certificate) now uses radius $3/2$, polynomial value above $1/8$ there and tail bound $23(2/3)^{100}$. The log series uses 40 positive odd powers and a geometric bound. For $J_1,J_0$ put $z=1/(1+3t)$ and $B(z)=\prod_i[1+(3p_i-1)z]=1-bz^2-cz^3$. The integrands on $[0,1]$ become $3(1-z)/B$ and $9z/B$. Each case has $k=|b|+|c|<1/10$. Twenty geometric terms leave error at most $k^{20}/(1-k)$ in $1/B$. All numerical comparisons use rational bounds.

These are constraints on entropy, work response and the area in the registered work chart. A physical application still needs the observer's information choice, independent proper range and area calibration, admissible variations and the link to gravitational response. No derivative is inferred by interpolating between two finite releases.
