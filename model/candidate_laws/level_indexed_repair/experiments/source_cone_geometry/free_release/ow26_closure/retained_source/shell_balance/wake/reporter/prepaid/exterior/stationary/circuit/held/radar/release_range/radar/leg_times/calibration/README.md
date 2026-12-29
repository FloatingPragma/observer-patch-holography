# A twofold change between two observer clocks

In the short parked echo, **two complete receipt intervals at 20 fit inside one interval at 27**. In the long echo, **two complete intervals at 27 fit inside the first two intervals at 20**. Both windows at 20 start with the arrival of the registered 27 → 20 ticket. The short window runs from 20[2] to 20[4], and the long one runs from 20[3] to 20[5]. The corresponding windows at 27 are 27[2] to 27[3] and 27[3] to 27[5]. Every endpoint ordering follows from the signed journals and survives every strictly increasing dating of their causal histories. [Two parked echoes and their identified tickets](../README.md)

Within each shot, divide 20's mean interval duration in its window by 27's mean interval duration in its window. This ratio is less than **½** on the short shot and greater than **1** on the long shot. It therefore increases by a factor **strictly greater than two**, even if every individual interval varies. Independent choices of time origin and overall unit on the two shots cancel in these ratios.

### How steady can both clocks be?

Allow each observer its own nominal period, held across both preparations. If each complete interval lies between $1-\epsilon$ and $1+\epsilon$ times its observer's nominal period, the exact condition is

$$\epsilon>3-2\sqrt{2}=0.171572875\ldots.$$

At least one interval must therefore depart from its clock's nominal period by **more than 17.1572875%** in any such common calibration. Strict causal order excludes equality. If both observers must also share **one identical nominal period**, the sharp condition becomes **$\epsilon>1/3$**. These bounds concern the assignment of comparable durations to the receipts. A measured local receipt alone supplies no conversion to seconds.

More generally, normalize 27's allowed durations to $[1,A]$ and 20's to $[q,qB]$. The unknown $q$ sets their relative units. The short enclosure gives $2q<A$. The long one gives $qB>1$. Hence **$AB>2$**. A common fractional tolerance sets $A=B=(1+\epsilon)/(1-\epsilon)$. Giving either clock a perfectly fixed duration instead forces the other clock's maximum-to-minimum allowance above two. [Lean proof of necessity](ClockBounds.lean)

### The other endpoints allow exactly this bound

For any $A,B\geq1$ with $AB>2$, choose $d=\min(1/4,(A-2/B)/4)$ and $q=1/B+d$. The following dates cover **every receipt at both clocks** in the archived shots, including the entries after the returned echo.

| Shot | Successive dates at 27 | Successive dates at 20 |
|---|---|---|
| Short | $0,A,A+1$ | $d/2,\ d/2+q,\ d/2+2q$ |
| Long | $0,1,2,3,3+A,4+A$ | $1-d/2,\ 2+d/2,\ 3+3d/2,\ 3+3d/2+q$ |

The long gaps at 20 are $1+d,1+d,q$, all in its permitted band. The choice of $d$ puts the last short 20 receipt before the second 27 receipt, and the last long 20 receipt before the fifth 27 receipt. The remaining fixed comparisons follow directly from the table. Every unfixed endpoint in the finite order can be inserted strictly between its dated predecessors and successors. For a shared nominal period use $q=1$, $A=B>2$ and $d=\min(1/4,(A-2)/4)$ in the same table. This establishes sufficiency arbitrarily close to either threshold.

Run `python3 -ISB read.py` for the [exact-rational replay](read.py). It checks the complete 42- and 88-endpoint orders, including a feasible tolerance of **17.1572876%**. The only clocks constrained by the period bands are those of 20 and 27. The two fitted histories share a calibration, while their events retain their individual dates.
