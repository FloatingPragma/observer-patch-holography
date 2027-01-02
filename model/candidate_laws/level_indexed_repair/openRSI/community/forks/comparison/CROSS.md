# Can 33 tell which neighbour received the grant?

**2a and 2b · A comparison for [HULL](HULL.md).** Move the grant from 33 to 96. Does 33 record less net payment to 0? Exchange 96 and 0 and ask again. **Both differences are one unit after four grants** on every schedule. The limits per grant give the same positive cross term in both directions. This fixes the sign for the response to payment. Reading that sign as a spatial bearing still needs a calibration.

[New books](cross.gz) · [Acquisition and replay](cross.py) · [Earlier branch measurements](CALLS.md)

## Three paid preparations

Continue separate copies of the untouched settled seventeen-worker opening of [CALLS](CALLS.md), Level 2, seed 1492, 14 million at 58. Use each of the ten replacement schedules, both receipt priorities and both traversals. Choose one source $s$ from 33, 96 and 0 per copy. Give it one unit. On collection, 1, 37 and 7 count their own collector issues and apply their usual replacement rules. End the trial on the first collection without replacement. Repeat 48 times on that copy, retaining all local hands and counters. These are laboratory grants and cuts. The total funding includes the replacements and can differ between sources.

For each completed trial the laboratory takes the length of 33's book. Its clock is its own sequence of issues and receipts. A grant elsewhere can leave this book unchanged. The trial label and grant site are supplied, and the books can be compared after clearance. No elapsed time is inferred between stations. On 33's prefix through $N$ trials write $J_i(s)$ for issues to $i$ minus receipts from $i$. Read
$$
 X=J_0(33)-J_0(96),\quad Y=J_{96}(33)-J_{96}(0),\quad
 U=J_0(96)-J_0(0)+J_{96}(0)-J_{96}(96).
$$

We predicted the two signs and the controls from CALLS before acquiring the new books. In branch order 96, 38, 0, use the previously measured periodic words of return bits. A direct grant to an arm root has exactly the same effect on its subsequent issues as the unit from a call by 33. Both provide one surplus, the receipt itself leaves the hand unchanged, labels are blank and only one unit moves. Removing 33 disconnects the branches. Neither the other branches' counts nor the arrival slot enters the next issue. Thus each arm consumes its next bit on **either** kind of entry. A return adds a receipt at 33 and enables its next cyclic issue. A zero ends the trial. For a grant at 33 start with that issue directly.

All 60 combinations of source, schedule and priority reproduced the predicted 33 book through every cut. Reversing traversal left each record unchanged. The replay separately checks every grant against the recipient's book length and matches every internal issue and receipt on the seventeen books.

| Schedule | $X,Y,U$ after 48 grants |
|---|---|
| A | 8, 9, 44 |
| A2 | 10, 9, 41 |
| B | 10, 10, 40 |
| C | 12, 11, 36 |
| D, Dp, Dm, Dp3, Dm3 | 10, 9, 41 |
| D2 | 10, 9, 42 |

The first four pairs $(X,Y)$ are $(0,1),(0,0),(1,0),(1,1)$ throughout. At 21 grants $U=18$ for D, Dm and Dm3, versus $19$ for D2, Dp and Dp3. At 23 grants $X=4$ for Dp and Dm, versus $5$ for Dp3 and Dm3. The same limiting work permits these different early readings.

## Why neither sign can reverse

Write $c_i(m)$ for the number of calls down arm $i$ in the first $m$ issues at 33, and $L_i(k)$ for the number of zeros in its first $k$ bits. The final issue count is the **first** $m\ge0$ satisfying
$$
 \sum_i L_i(c_i(m)+N\mathbf1_{s=i})=N.
$$
At clearance each trial has one terminal loss. Before any further issue, if $n$ grants have begun, losses total $n-1$. Inserting the remaining $N-n$ possible direct arm entries into the prefix count adds at most $N-n$ zeros. Thus no smaller $m$ reaches $N$. For a grant site on an arm the left side is at least that for site 33 at every $m$, so 33 issues weakly fewer calls. On an arm $i$ away from both sites the net is simply $L_i(c_i(m))$. This proves $X,Y\ge0$ at every completed prefix without averaging. Strict positivity on one prefix alone would give no limiting magnitude.

## What the limits measure

Let $r_i$ be the return fraction on one period, $q_i=1-r_i$ and $S=\sum q_i$. After $3T+b$ issues at 33 let $u_i$ mark the first $b$ arms, $0\le b<3$. Arm $i$ has $k_i=T+u_i+N\mathbf1_{s=i}$ entries. Write $d_i=q_i k_i-L_i(k_i)$, a bounded periodic discrepancy. Since losses sum to $N$,
$$
 ST=N\lambda_s+\sum_i(d_i-q_i u_i),\qquad
 \lambda_{33}=1,\quad \lambda_i=r_i .
$$
Subtract the returns from the calls. Then
$$
 J_i(s)=N(q_i\lambda_s/S-r_i\mathbf1_{s=i})+R_i,\qquad
 R_i=q_i\left(u_i+\frac{\sum_j(d_j-q_j u_j)}S\right)-d_i .
$$
Hence for an arm $j$ the limiting difference per primary grant is
$$
 \lim_{N\to\infty}\frac{J_i(33)-J_i(j)}N=G_{ij}
 =r_i\mathbf1_{i=j}+q_i q_j/S .
$$
This expression follows from branch records alone. The experiment uses $j=96,0$. Comparing afterwards with the separate [work purchases](ADVANCE.md) gives their entire displacement matrix exactly. The continuation assumes adequate book capacity.

For each hand phase the residual is affine in the three discrepancies. Take their individual minima and maxima over a period. The replay checks all eight corners and all three phases. The spans of $R_0,R_{96}$ are each below $5/2$ and that of $R_0-R_{96}$ is below $15/4$ on each schedule. Consequently for $z=G_{0,96}$ and $L=G_{00}+G_{96,96}-2z$,
$$
 |X-Nz|,\ |Y-Nz|<5/2,\qquad |U-NL|<15/4 .
$$
At 48 trials the recorded counts give $z>0$ and $L<1$ even at these error bounds. The other HULL completion gives $z'<-1/20$ and $L'>1.17$ if used to predict these response coefficients. This comparison uses no inverse fit of a work panel.

## Two ways to predict the same held comparison

At D2 the [entropy argument](DIRECT.md) selects the acute option if the same positive-gain ceiling for ordinary ellipsoid surface holds at D2 and is attained at A2 at the same volume. The transfer test needs none of these entropy or surface assumptions. At 48 trials it reads $X=10,Y=9,U=42$. The bounds alone give
$$
 z>(9-5/2)/48,\qquad L<(42+15/4)/48=61/64 .
$$
Both exclude DIRECT's obtuse coefficients. From the two return fractions and the sum of all three loss fractions the exact limits are $z=49210/258413$ and $L=1132804/1292065$, the acute values. This is a new grant protocol on the same branches. Both comparisons use the settled opening and share branch data. Their agreement does not prove the entropy ceiling. For example, an area proportional to the trace still agrees with the entropy ordering and the transfer readings.

**Open physical premise.** Both spatial completions can still describe the same worker link lengths while assigning the measured currents the same law. To identify a physical angle one needs an independent relation between a mixed direction in the observers' survey and this response. For instance, under HULL's five distances and volume, a calibrated direct squared range from 96 to 0 with error at most 0.08 in the work unit would separate them at threshold 1. A route through 33 cannot supply that direct range. The boundary shape and any gravitational consequence remain separate premises.

Run `python3 -IBS cross.py` here. In the model environment `python3 -IB cross.py --acquire` also repeats the native runs and compares every uncompressed byte.
