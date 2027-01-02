# One order comparison decides whether the clock can fit

**2b · OW-26/27 · bounded Level 202 opening 1486.** Observer 40's receipt 151 reports that 19 has reached at least receipt 197. Under the two proposed rate laws and a fixed local rule for pricing the gaps, the other delivered marks force a much tighter prediction. **40[151] must fall in the first two fifths of the gap from 19[197] to 19[198].** This is a comparison in the proposed stationary calibration. It is meaningful without a common clock origin.

Yet 19[198] belongs to purchase one and 40[151] belongs to purchase two. If the observers require their clock comparison to respect the clearance between these purchases, both rate laws fail for every price table of this kind. Dropping this one order requirement makes a difference. A single fitted table at the square-root rates respects every delivered mark on all seven histories, while reversing this order.

[Signed records](seven.json.gz) · [Acquisition](acquire_fronts.py) · [Exact replay](one_boundary.py) · [A shorter proof with four cuts](POOLED.md) · [A competing calibration](MARK_PRICES.md)

## Exactly which comparison is at stake?

Use rows 1, 4, 6 and 7 of the [seven preparations](SEVEN_PLAN.md), command, route and shift zero, thresholds 113 and 118. Count receipts from first clearance, without resetting over 104 purchases. Test each priority separately. Use row 1 for the prediction. The others test whether the clock rule transfers. Receipt 151 at 40 carries mark 197 from 19, and 198 at 19 carries mark 148 from 40, subtracting the opening counts. Neither mark orders these two receipts.

* **With the registered stops.** The acquisition at each clearance reads both receipt totals and retains the two signed segments before admitting the next set of grants. At the first stop on row 1 the changes are 198 and 150. Preserving this stop as an intervening event forces 19[198] before 40[151]. No duration of a service step enters the argument.
* **With only the endpoint records of payments and carried counts.** The service stopping condition is no timing report delivered to either station. To use the extra comparison on a physical trial, have the grant controller acknowledge 19[198] before admitting the next purchase and match the first receipt at 40 to that purchase. The endpoint test alone retains both possibilities for the order until one also chooses the clock model or adds a comparison.

## What the ten paths imply

Date each gap by a fixed, strictly positive price for the pair consisting of the ending receipt number modulo three and the increase in the opposite mark. Each station has its own table. Use the same prices across trials, including gaps crossing cuts. Allow arbitrary origins on each trial. Compare the prices in 19's units with a stationary conversion multiplier on 40's prices. Normalize the multiplier on row 1 to one. Call it z on rows 4, 6 and 7, all with endpoint totals 198 and 144 per purchase, against 198 and 150 in row 1. The result holds whenever

```math
z\ge \frac{127125}{124558}.
```

Both $\sqrt{25/24}$ and $25/24$ meet the bound. Write $a_i,b_j$ for the translated dates of 19[i] and 40[j] on the indicated row. In this table every triple $(i,j,w)$ gives $w(a_i-b_j)\gt 0$ by a mark and local order.

| Row | Ten comparisons |
|---|---|
| 1 | (27,22,9329), (20393,15451,−159) |
| 4 | (169,130,3299), (20562,14962,84), (77,43,−3383) |
| 6 | (20562,14962,437), (77,43,−437) |
| 7 | (169,130,305), (20459,14869,−38), (20471,14875,−267) |

Let S be their positive sum. Subtract $9170(a_{198}-b_{151})$ on row 1. All clock origins cancel separately. For each station count contributions to the six prices in phase order 0, 1, 2, within each phase advance 0 then 3. All other contributions cancel. The replay obtains the coefficients

```math
\begin{aligned} 19:\quad &(-5503,-84,-5184,-1083,-50,-9821),\\ 40:\quad &(113526,1098521,1017000,195047,884816,327231)\\ &-z(111240,1076365,996464,191141,866966,320639). \end{aligned}
```

The largest ratio in the second vector is the stated threshold. Every coefficient is nonpositive. The first price at 19 is precisely $a_{198}-a_{197}$ on row 1. Thus

```math
9170(a_{198}-b_{151}) \ge S+5503(a_{198}-a_{197}).
```

The carried mark gives $a_{197}\lt b_{151}$. Since $5503/9170\gt 3/5$, the claimed fraction follows. These weights were found after inspecting the histories. The prediction concerns the disputed order and the fractional location, neither of which was assumed in the ten paths.

## An extra delay on the direct return

There is also a test **without any comparison of clearance times**. On row 1 follow the matched postings below. These indices count all postings, including issues. The right column counts uses of the indicated directed link. Each match has the same occurrence number in the sending and receiving books.

| Sender and posting | Receiver and posting | Use |
|---|---|---:|
| 8 at 1081 | 19 at 393 | 197 |
| 19 at 394 | 8 at 1083, or 1082 with reversed priority | 66 |
| 8 at 1087 | 19 at 395 | 198 |
| 8 at 1089 | 21 at 555 | 198 |
| 21 at 556 | 38 at 483 | 93 |
| 38 at 484 | 23 at 874 | 81 |
| 23 at 878 | 40 at 301 | 151 |

Require the same time comparison to respect local succession and the direction of these transfers. After receipt 197, observer 19 sends to 8. Observer 8 receives this before issuing the reply at posting 1087. From that issue a second path through 21, 38 and 23 leads to receipt 151 at 40. Thus 8 sends its reply **before** the first two fifths of the gap have elapsed. The direct reply arrives at 19 as receipt 198.

In 19's comparison units, the elapsed time from sending at 19 to receiving at 8 is less than $3667/9170$ of the gap. The elapsed time from sending the reply at 8 to receiving at 19 is greater than $5503/9170$ of it. No limit on the handling time at 8 is needed beyond nonnegativity. The return takes over 1.5 times the outward duration. If both directions have the same flight time and all additional delays are nonnegative, **more than one third of the return duration must be extra delay**. A registered prompt reciprocal exchange on these postings would reject this combination of clock and rate assumptions. The archive identifies the transfers. It gives no measurement of their flight times or proof that either transfer is a light signal.

## Why the extra comparison matters

Keep only the endpoint inequalities from local succession and delivered marks. Try the following positively priced gaps. Treat the advance until the ending receipt as a jump only when it equals three.

| Station | Price type | Phase 0 | Phase 1 | Phase 2 |
|---|---|---:|---:|---:|
| 19 | Either | 500000 | 1000 | 1000 |
| 40 | Other | 318197 | 1000 | 9884 |
| 40 | Jump | 500000 | 383792 | 396423 |

Give the first receipt at 19 date 495000 and the first at 40 date zero. Multiply dates at 40 by $\sqrt{150/R}$ with R equal to its receipts per purchase. The table and origins are fixed across all seven preparations. They were fitted to these records. The replay checks every strict comparison by squaring nonnegative numbers and comparing integers. On row 1 the disputed receipt falls exactly $3/250$ of the way through the gap. This witness makes no claim to realize the registered clearance protocol, the other stations' physical clocks or a measured rate. An earlier-history dependence, extra price at a cut or a failure of stationary conversion can also change the answer.

Run **python3 -IBS one_boundary.py** for the weights and the witness at both priorities.
