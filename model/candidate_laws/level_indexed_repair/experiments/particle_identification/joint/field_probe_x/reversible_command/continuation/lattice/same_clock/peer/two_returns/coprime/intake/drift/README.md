# How often must a clock calibration change pace?

**2a and 2b · Bounded Level 202, q97, seed 1477.** On the twelve-buyer release A, let observer 12 count equal durations between receipts. Then the spacing that 27 assigns to its own receipts must **fall, rise, fall and rise** somewhere in the compared intervals. On B it must fall again. This holds even when every payment can wait for a different time. If both clocks can vary, there is still a sharp limit on their combined variation.

Use the [two-direction comparison](../../../../../../../../../../../../tidal_shape/loops/EXCHANGE.md) of the [original records](../../../../../../../../../../../../tidal_shape/loops/source.json.gz). Take separate copies after the release from 7 at observer 18's receipt 57, with the [three source preparations and purchases](../../../../../../../../../../../../tidal_shape/loops/SOURCE.md). This is a different experiment from the [purchases at S and T](../README.md). Only the method of comparing receipt intervals transfers.

## An observable test for gradual drift

Translate the receipts at 27 and 12 to increasing dates $X_i,Y_j$ respecting the directed payments. For consecutive spacings $d_i=X_{i+1}-X_i$ define

$$
V_X=\prod_i\max(d_{i+1}/d_i,d_i/d_{i+1}).
$$

Define $V_Y$ likewise. Doubling a spacing and then halving it costs a factor four. For monotone drift $V$ is simply longest divided by shortest spacing. The comparison uses each book from its first to last credit in the directed constraints, with independent initial dates and no assumed tick size.

| Purchase | Strict lower limit on $V_X V_Y$ for A and C | For B |
|---|---:|---:|
| Two units at 12 | 16 | 4 |
| Seven units each at six buyers | 7056/4225 | 49/8 |
| Seven units each at twelve buyers | 9 | 46656/4225 ≈ 11.04 |

For example, a calibration with monotone drift at both observers and a factor of three or less between the longest and shortest gap on each book fails the twelve-buyer test on all three preparations. The [single spread limits](../../../../../../../../../../../../tidal_shape/loops/EXCHANGE.md) alone are 5/2 and 12/5 there. A more variable clock can still fit. No sustained free frequency or physical duration is assumed.

## Five crossings on the twelve-buyer A record

Match payments by ordinal on each directed door. Write $+k$ when 27 issues to 12 after credit $x$ for delivery at $y$, giving $X_x<Y_y$. Write $-k$ for the converse, so $Y_y<X_x$. The following disjoint intervals occur in order on both books.

| Two payments | 27's credits | 12's credits | Some 27 gap divided by some 12 gap |
|---|---|---|---|
| +25, −26 | 171–174 | 221–224 | > 1 |
| −26, +27 | 174–176 | 224–225 | < 1/2 |
| +27, −28 | 176–180 | 225–230 | > 5/4 |
| −32, +34 | 192–198 | 242–247 | < 5/6 |
| +35, −37 | 201–206 | 250–255 | > 1 |

In the first row the three gaps at 27 strictly enclose the three at 12. The longest inside the 27 interval therefore exceeds the shortest inside the 12 interval. In the second row the enclosing observer changes. Comparing averages proves each listed bound, with a pair of individual gaps witnessing it. The chosen gaps need no synchronization.

The resulting five ratios change by factors strictly above $2,5/2,3/2,6/5$ in order. Their product is nine. Each change in ratio costs at most the product of the two books' changes between its witnesses. The intervening steps never count twice. This proves $V_X V_Y>9$. The corresponding alternating thresholds on B are $1,26/27,2,5/6,4/3,1$.

## Sharpness and replay

Run `python3 -IBS check.py` here. The [reader](check.py) replays all nine purchases with the [original checker](../../../../../../../../../../../../tidal_shape/loops/exchange.py). The displayed witnesses were selected retrospectively. As a control the isolated purchase retains the same product bound of four on the **spread** for all arms. Counting successive changes separates A and C from B.

For each lower bound the reader also constructs dates approaching it. Put $Y_j=j$. Set $X_x=y$ at the selected endpoints, interpolate linearly between successive endpoints and extend the first and last slopes to the remaining credits. On these books every directed inequality holds weakly, all gaps are positive and the variation equals the table entry. Mix with an arbitrarily small positive weight of the strict solution from the original checker at the same uniform Y spacing. Every payment then has room to travel. Continuity gives the infimum, and the replay checks a strict rational example within one millionth for every entry.

Sharpness applies to the retained two-book comparison. Extra observations can tighten it. The bounds apply to spacings on a common comparison of records. They assign no cause to changes of pace and do not fix a common physical second.
