# Can the signs affect a reading outside the code?

**Janus Scatter · 2a · Observer measurements.** Consider two openings on 80 homes. Give every page a positive second sign. On the other opening change that sign on just the first contact of home 0, keeping every request and verdict fixed. The first pulse sign there must change with the second. Hide the openings, all copies and the individual pulse signs. At home 0 compare two directions arriving at entry 11 with one fresh first reply received by its neighbour.

For this reading the total variation distance between preparations is **at least 0.00721** under Janus Scatter. Under the [independent-sign rule](../janus_turn/LOSS.md) it is **below 0.000000021**. The first bound is a lower bound for three directions. The second holds even for the complete words newly authored at entries 10 and 11. Both bounds concern distributions under ideal draws. Neither says that a single trial identifies the opening.

[Plan](PLAN.md) · [Local operation](law.py) · [Readers](reader.py) · [Return calculation](RETURNS.md) · [Test](test_signal.py)

## How three ties enter a later reading

Use the positive hand. Set $\eta=\sqrt5/72$, $M=(3\eta-\eta^3)/2$ and $\lambda=32/729$. Fix the history just before a home writes its three comparison pairs at an active entry. Call the product of its incoming contact signs $U$. Each vote $T_i$ uses the orientation of the three signed directions in a comparison, with a tie decided by the second sign $b_i$ of its last page.

The fresh requests make the three orientations independent given the history. Each ties with probability $4/9$ since three distinct axes have probability $(5/6)(4/6)$. Counting ties as zero, the mean orientation is $\eta$ by the [comparison table](../janus_turn/LOSS.md#what-survives-one-comparison-pair). The fresh second signs are [pairwise fair](CAPACITY.md) given the directions. Their product is $U$ because each first mask appears twice and the contact rule preserves the product.

Therefore $\mathbb E T_i=\eta$ and
$$
\mathbb E[T_0T_1T_2]=\eta^3+(4/9)^3 U.
$$
One or two ties contribute zero. The majority is half the sum of the votes minus half their product. The expected comparison route on the **next** entry is
$$
m(U)=M-\lambda U .
$$
It is about 0.00267 for positive product and 0.09047 for negative product. For independent second signs the triple tie contributes zero and the mean stays at $M$. The distinction requires the tie rule. If ties used separate fair coins, the same sign transport could remain perfectly reversible and the predicted effect on this route would vanish.

## A detector that sees three directions

At the last active entry $r$ choose contact $k$. Call the signed directions arriving on $k-1,k+1$ respectively $p,q$. They were authored at $r-1$. Call the fresh first signed reply on $k$ at entry $r$ direction $a$. Use the actual service receipt to identify this reply. Disclose no route, slot of origin, earlier word or individual pulse sign. Score
$$
D=a\cdot(p-q)-\tfrac M3(1-p\cdot q).
$$

Fix the history through entry $r-2$. This includes the signs determining $U$ at the home on entry $r-1$. The two arriving directions use fresh choices at other homes, independent of the three local votes conditional on this history. A first signed reply to input $s$ has mean $s/3$ by the second moment of the twelve uniform requests. Its input at $k$ is $p$ or $q$ according to the new route. Thus, still conditioning on the history,
$$
\mathbb E[D\mid p,q]=-\tfrac{\lambda U}3(1-p\cdot q).
$$

The two neighbours are distinct. Each second direction has conditional mean $\rho$ times a unit input by the [one-pair transition](../janus_turn/LOSS.md#what-survives-one-comparison-pair), where $\rho=(2+\sqrt5)/36$. The extra sign products leave the verdicts of that entry unchanged. Independence between these two authors gives $|\mathbb E[p\cdot q]|\le\rho^2$. The [reversible rotations](CAPACITY.md) fix $U$ from the opening alone. Averaging over the hidden history gives
$$
-U\,\mathbb E[D\mid\text{opening}]\ge \lambda(1-\rho^2)/3.
$$

At $p=-q$ the extremes are $-2-2M/3$ and $2-2M/3$. Every other case lies between them since $|p-q|\le\sqrt{2+2/\sqrt5}$ then. The range has width four. Two openings giving opposite products at the chosen home therefore separate its three-direction distributions by at least
$$
\tfrac{\lambda}{6}(1-\rho^2)>0.00721
$$
in total variation. This uses the finite inequality that a difference of expectations is at most the range width times total variation.

## One opening and one observer

A single negative opening on contact 0 of home 0 among otherwise positive signs leaves one negative sign at every step. Every home turns its sign triple in the positive sense. From the chart the negative sign reaches homes 4, 12, 16, 8 and 0, and repeats. On receipt 10 the product at home 0 is negative. With the other opening it is positive. Take $r=11$ and $k=0$. Home 0 uses its pair of arrivals and its own authored reply. A separate pooled audit can match that reply to home 4’s receipt at entry 12. Home 0 never receives that final receipt. The opening sign changes the distribution of the comparison although no individual pulse sign enters this score.

For independent signs the same opening change affects one home’s initial inputs, including the tie rule. Apply the [loss bound](../janus_turn/LOSS.md) to all newly authored words starting at entry 10, with $n=9,k=1$ in that bound. The total variation is at most $3\varphi\rho^9<2.1\times10^{-8}$. Discarding all but the three directions cannot increase it.

The [release test](PLAN.md) instead uses ordinary random openings and all three arriving directions and first replies in a conditional likelihood comparison. It is a separate test. The seed 32 comparison checks the contact paths. It cannot measure a separation of distributions by itself.

The effect has a classical explanation. A controller carrying the same product and biasing a fresh routing coin to $m(U)$ would reproduce this conditional first-reply distribution. The test alone does not distinguish that controller from the vote mechanism. The proof uses the actual vote rule. The contact numbers and comparison counts have no calibration as distances or elapsed times. The final law remains open.
