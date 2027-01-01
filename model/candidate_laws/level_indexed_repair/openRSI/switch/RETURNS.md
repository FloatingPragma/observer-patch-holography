# Six intervals on 12's clock from returns at 27

**2a and 2b · bounded Level 202, q97, seed 1477.** On [preparation B](GAPS.md#the-record), 27 can compare six intervals at 12 using only durations between its own receipts and five control exchanges. The test predicts which intervals are equal, which is longer and the ratios of their **differences**. Two unequal reference intervals at 12 would fix four more. It requires repeatable transmission and local handling costs. The [words](../../experiments/tidal_shape/loops/source.json.gz) establish the cancellations available to the observers. They supply no independent duration measurement.

## Match the exchanges

Use the twelve-buyer continuation of $(4,1,1,0,0)$ at 18's receipt 57. Observer 27 starts at 104 and 12 at 153. Match the 37 outward payments by door ordinal. In each case the first issue back to 27 after that arrival has the same ordinal in the reverse direction. It reaches 27 before the next outward payment. This identifies a causal path. A deliberate reply protocol is unnecessary.

Write $X$ for dates at 27 and $Y$ for dates at 12, each in its own hypothetical calibrated units. For a round let $x$ be the last receipt before launch at 27, $x'$ the return there, $y$ the arrival at 12 and $z$ the last receipt at 12 before sending back. Exactly six rounds have $z>y$. Write $D_y=Y_z-Y_y$ in these cases. For a local issue, list the peer of the last incoming credit followed by the peers paid since that credit and before this issue.

| Round | $x\to x'$ at 27 | $y\to z$ at 12 | Launch at 27, incoming then paid | Return at 12, incoming then paid |
|---|---|---|---|---|
| 27 | 176 → 177 | 226 → 228 | 46 then 44, 46 | 25 |
| 33 | 194 → 196 | 244 → 245 | 44 | 25 |
| 34 | 198 → 199 | 247 → 248 | 46 | 25 |
| 35 | 201 → 202 | 250 → 251 | 46 | 25 |
| 36 | 203 → 204 | 253 → 254 | 46 | 25 |
| 37 | 206 → 207 | 256 → 257 | 46 | 25 |

The following five controls have $z=y$.

| Round | $x\to x'$ | Launch at 27 | Return at 12 |
|---|---|---|---|
| 22 | 162 → 163 | 46 | 27 then 5, 25 |
| 23 | 165 → 166 | 46 then 46 | 27 then 5, 25 |
| 28 | 179 → 180 | 46 then 44, 46 | 27 then 25 |
| 29 | 182 → 183 | 46 then 46 | 27 then 25 |
| 32 | 191 → 192 | 44 | 27 then 5, 25 |

## One clock predicts four held intervals on the other

Assume the round-trip travel contribution $d$ is fixed on these paths. Outward and return travel may differ. The launch delay $u$ and final response delay $v$, each measured from the last local receipt to the relevant issue, may be arbitrary positive functions of their respective table columns, expressed in 27's units. This excludes an extra dependence on earlier intake history or round number. Let $s>0$ convert durations at 12 into units at 27 over this domain. Then
$$
 X_{x'}-X_x=d+u+v+s(Y_z-Y_y).
$$
No issue date or cross-observer time origin has to be read.

Write $g_i=X_{i+1}-X_i$. Subtract controls with identical reply columns to isolate launch differences. Rounds 28 and 29 remove the cost of changing 46 then 46 to 46 then 44, 46. Rounds 23 and 22 remove the cost of changing 46 to 46 then 46. Rounds 32 and 22 compare the two incoming peers. The six corrected returns are therefore
$$
\begin{aligned}
 R_{226}&=g_{176}-g_{179}+g_{182}-g_{165}+g_{162},\\
 R_{244}&=g_{194}+g_{195}-g_{191}+g_{162},\\
 (R_{247},R_{250},R_{253},R_{256})&=(g_{198},g_{201},g_{203},g_{206}).
\end{aligned}
$$
The [symbolic replay](returns.py) cancels one independent parameter per local word. Each result equals
$$
 R_y=C+sD_y,\qquad C=d+u(46)+v(25)>0.
$$

If 12 measures distinct $D_a,D_b$, predict each remaining duration as
$$
 D_y=D_a+(D_b-D_a)\frac{R_y-R_a}{R_b-R_a}.
$$
The two anchor differences must have the same sign and the inferred intercept must be positive. If the single-tick readings at 12 are all equal, including the two individual ticks in the longer span, the five single returns must agree at some $R$ and $R<R_{226}<2R$. Then $sD=R_{226}-R$ and $C=2R-R_{226}$. This last statement concerns only the selected intervals. The [ordering constraints](../../experiments/tidal_shape/loops/EXCHANGE.md) concern a longer stretch of both books.

For a bounded error $\epsilon$ on each raw round duration, the corrected errors are at most $5\epsilon,3\epsilon,\epsilon,\epsilon,\epsilon,\epsilon$ in row order. Use the sum of the respective bounds for each difference. An anchor difference whose allowed range includes zero does not fix the scale. This estimate needs the same overhead law in the controls and in the target rounds.

## Which ambiguity survives?

The replay constructs comparison dates on the two complete 215-entry local words. All 74 matched payments have positive delay 20 in these artificial units, both local orders hold strictly and the same local handling rule applies on rounds 2 through 37. These dates are controls, independent of the simulator schedule.

| Durations at 12 in table order | Corrected returns at 27 |
|---|---|
| 20, 10, 12, 14, 16, 18 | 72, 62, 64, 66, 68, 70 |
| 20, 10, 10, 10, 10, 10 | 72, 62, 62, 62, 62, 62 |

In either control move just the six final receipts from 25 at 12 one unit later. Every date at 27 and every launch and arrival on the shared link stays fixed. The six durations at 12 each rise by one, while the common final response cost falls from eight to seven. Thus even knowing every date at 27 and the travel time leaves an additive ambiguity. A measured response cost or suitable anchors matter. This construction respects the two-book projection. It makes no assertion that a full-network timing with all other observers fixed allows the change.

Run `python3 -IBS returns.py` here. A differing corrected contrast can come from nonrepeatable handling or travel. Giving it a gravitational interpretation would require an independent physical calibration of both.
