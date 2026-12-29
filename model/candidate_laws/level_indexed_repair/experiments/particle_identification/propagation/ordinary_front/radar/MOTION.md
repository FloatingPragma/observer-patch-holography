# Could uniform relative motion explain the returned clock stamps?

The far target T had heard of source S's receipt **781** by T's own receipt **117**. S never received a stamp as high as 117. Even this one-way record sharpens the [earlier two-way timing test](COORDINATES.md). In a flat-spacetime account with S inertial and constant proper duration per receipt at each station, T's speed relative to S must reach at least **0.53277 c** during T receipts 106–117. The near pair requires at least **0.96824 c** during T receipts 1734–1735. Each experiment uses its own S and T. An alternative account with both stations at rest reproduces the stamp comparisons when T's receipt durations can vary.

## What the two clocks recorded

Let S assign its own receipt events dates 1, 2, … . Whenever T receipt $j$ already acknowledges S receipt $u_j>0$, its date in S's account is at least $u_j$. If S receipt $v_j$ first confirms T receipt $j$ or higher, that date is at most $v_j$. Either side is usable on its own. Comparing every pair of T receipts gives the following outward bounds. A mean advance is the change in the assigned S date divided by the number of T receipt intervals.

| Panel | Slow interval, mean advance at most | Fast interval, mean advance at least | Fast / slow, at least |
| --- | --- | --- | --- |
| Far, 792 S receipts and 118 T receipts | T 46–106, $(643-6)/60=637/60$ | T 106–117, $(781-643)/11=138/11$ | $8280/7007$ |
| Near, 1,741 receipts at each end | T 1735–1737, $(1736-1735)/2=1/2$ | T 1734–1735, $1735-1733=2$ | $4$ |

These are the sharp bounds from the non-strict **stamp windows alone**. The [reader](motion.py) exhibits dates for every T receipt that satisfy every window and attain the two extremal rates. Requiring strictly positive flight times can tighten a bound. It also checks both entire tapes after erasing the initiating bit. Both pairs give exactly the same clock results on the erased control. [Endpoint records](books.json.gz)

## A held speed or clock measurement could separate two accounts

In the inertial rest frame of S, write $t$ in S receipt units. Suppose T's consecutive receipts span a common proper duration $h$ in those units. Its value is unknown and can differ from one. Special relativity gives $dt=\gamma\,d\tau_T$, with $\gamma=1/\sqrt{1-v^2/c^2}$. Each mean advance in the table is therefore $h$ times a mean of $\gamma$ over T proper time. The unknown $h$ cancels. If the fast-to-slow ratio is at least $R$, the peak $\gamma$ during the fast interval is at least $R$, because the slow interval's mean is at least one. Hence $\sup |v|/c\ge\sqrt{1-R^{-2}}$. Uniform relative motion at any speed fails both comparisons. An independent speed cap below the corresponding bound would exclude this whole flat, stable-clock account on that pair. Bounded clock drift can be included: if T's longest proper receipt duration is at most $k$ times its shortest and S's period stays fixed, the lower bound on peak $\gamma$ becomes $R/k$.

For the stationary control put both endpoints at rest in flat space, with one-way light time $1/8$ of S's period. Allow the relay to hold reports and T to use unequal receipt durations. The reader places every T event at least $1/4$ inside each available causal boundary. Every newly acknowledged positive stamp can travel between these fixed endpoints with time to spare, and repeated stamps retain the earlier information. T's proper receipt intervals in this example run from $1273/120$ to $277/22$ S periods on the far pair and from $1/4$ to $5/2$ on the near pair. This construction accounts for the two peer-stamp sequences; it assigns no physical lengths or clocks to the intervening relays. Neither the speed bound nor the stationary account establishes what was moving or a gravitational source. Run `python3 -ISB motion.py` to repeat the exact comparisons.
