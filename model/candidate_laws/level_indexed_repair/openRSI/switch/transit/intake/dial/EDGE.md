# A clock comparison from 149 through 186 to 233

**2b · bounded Level 202 · q97.** Observer 233 starts empty. Three payments reach it from 149 through 186. If each of the two directed contacts repeats its delay on those payments, **all three readers must agree on the ratio of the later interval to the earlier one**. Their receipt counts give different ratios. This tests a choice of clock on the [five purchases](../CLOCK.md) at both priorities of 27.

[Signed books and preparation](../CLOCK.md#what-was-measured) · [Expanded comparison](../pulse/README.md) · [Exact replay](edge.py)

## Three successive handoffs through 186

Write $[a,b]_u$ for the duration between intake closes at receipt numbers $a,b$ of $u$. Count from the cut at 233 and use lifetime credits at 149 and 186. Each row gives two matched payments made in the first service after an intake. Each delivery belongs to the intake ending at the next indicated close.

| 149 | 186 | 233 |
|---:|---:|---:|
| 16 | 9 | 3 |
| 19 | 12 | 5 |
| 22 | 15 | 6 |

Assume elapsed readings at each observer convert into comparable durations by a constant positive scale over the intervals tested. Origins and scales can differ. Subtract successive rows. Each contact delay cancels, giving the local prediction

$$
\frac{[19,22]_{149}}{[16,19]_{149}}
=\frac{[12,15]_{186}}{[9,12]_{186}}
=\frac{[5,6]_{233}}{[3,5]_{233}}.
$$

Neither the relative units nor the origins enter this test. Taking one equal increment per receipt gives $1,1,1/2$. That calibration fails the joint test. The signed books establish the matches. An independent physical duration reading remains open.

**Change one delay.** The closes 233[6] and 280[4] are joined. The only payment equation crossing from that pair to the rest is the one from 186[15] to 233[6]. Release that equation and shift both closes together by a sufficiently small amount. Every other delay and strict order survives. The first two ratios stay fixed while the third moves.

## How much can the newly occupied readers tell 110?

Extend the [directed price test](../README.md) to all workers. A worker with one more receipt than issue started the purchase empty, since it ends with one unit. Match ordinals before discarding the arrow for its first receipt. That receipt can leave the worker unable to issue. After it, every further receipt requires service before another intake. The remaining consecutive runs identify the closes. Keep each worker's full local order.

For each retained payment assume a positive repeatable delay $d_{uv}$ from sending close to receiving close. Put $R_{uv}=d_{uv}+d_{vu}$, $R=R_{0,5}$, $Z=R_{110,83}-R$ and $S=R_{1,4}+R_{2,11}-2R$. On the original eight purchases the rank of the shared price equations rises from 210 to 227. The counts at 0 and 5 stay the same.

* **Shared prices across eight purchases** fix 818 of 826 gaps in rounds $R$. Eight depend on $Z$.
* **Separate prices per purchase** fix 814. Eight depend on $Z$ and four on $S$.

Even assigning dates to **every entry of every newly occupied worker** leaves the indicated ambiguities. The following price changes preserve all those dates and all prices touching those workers.

| Change | Add one | Subtract one on each | Scope |
|---|---|---|---|
| $Z$ alone | 110→83 | 83→114, 190→237 | All eight together, also +0 separately |
| $S$ alone | 2→11 | 11→24, 190→237 | Moved B separately |

The [replay](edge.py) starts with a strict integer fit at price 10,000 on every edge. Multiply dates and prices by ten. Sum each change along signed tree paths and shift each component origin to keep the new readers fixed. All resulting date shifts have magnitude at most two. Leave entries outside the graph fixed. The check verifies each edge, so either sign and even both changes together on B preserve all orders. On +5 and +14 the equations already force $Z=0$.

## An independent reading at a resident

Keep separate prices. Write $C=[5,6]_{233}$, $H=[12,13]_{149}$ and $L=Z$ except on B, where $L=Z+S$. Let $G=[28,29]_{110}$ and $D=[21,22]_{110}=R$. The exact equations give

$$
\frac{L}{R}
=p\frac{C}{[3,5]_{233}}-2\frac{H}{[14,15]_{149}}-n.
$$

| Purchase | $p$ | $n$ | $G/D$ | $j$ |
|---|---:|---:|---:|---:|
| A | 10 | 91 | 39 | 56 |
| +0 | 9 | 52 | 27 | 29 |
| +5 | 9 | 58 | 28 | 34 |
| +14 | 8 | 60 | 31 | 32 |
| B | 10 | 86 | $36+S/R$ | 54 |

To verify, the two denominators are $pR$ and $2R$. The three gaps from 149[19] through 149[22] are $(n-3)R+L$, $3R$ and $H$. Their sum equals $C$ by the matched payments. Thus 149 can also infer $L/R$ locally from its first of those three gaps. At 186 the ratio $[13,14]_{186}/[7,8]_{186}=j+Z/R$ separates $Z$ from $L$. Together these give 110's two ratios $G/D$ and $[29,30]_{110}/D=1+Z/R$.

**One more check on B.** Observer 3 alone can separate both changes. Its three consecutive intervals from credit 160 to 163 are $7R+S$, $R-S$, $27R+Z+S$. One eighth of the sum of the first two gives the local reference $R$.

Run `python3 -IBS edge.py` here. The checks use exact integer elimination on the signed payment paths and strict order controls. All duration claims depend on the stated delay and scale assumptions.
