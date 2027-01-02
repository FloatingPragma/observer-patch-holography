# Four intervals within complete payment turns

**2b · Level 202 opening 1486.** If the [complete-block ratios](CYCLES.md) give stationary clock rates, at least one of four intervals at 19 and 40 must change by **more than 1.3%** between two preparations with the same local signed history through that interval. Every comparison lies within one purchase. It needs no synchronization of the two clocks. Two simple tests of carried marks at 40 suffice to fit the payment order again.

[Signed records and delivered marks](cycles.json.gz) · [Exact replay](renew.py) · [Single-purchase test with simultaneous starts](BOUNDARIES.md)

## What is transferred?

Use the [five purchases](CYCLES.md#the-measured-fraction) repeated 104 times without resetting. Command, shift and route are zero, thresholds 113 and 118. Hold priority fixed for each test and repeat it at the other priority. Let $N_{19}=9984+12X$ and $N_{40}=22464-12X$ count receipts over all 104 purchases. Assume the matched complete blocks give the rate ratio

```math
R_X=\frac{\text{rate at 19}}{\text{rate at 40}} =\frac{k_{19}}{k_{40}}\sqrt{\frac{N_{19}}{N_{40}}},
```

with fixed positive gains. Use this ratio **within** each purchase under study. This stationarity is an extra hypothesis. There is no square-root prescription for a shorter interval, no assumption of equal duration for successive turns, and no need to identify clock origins, even across purchases at the same X. A directed payment path must take positive time.

Ask whether elapsed readings can depend only on the signed history from the opening cut, including the ordinal. Brackets count receipts continuously from that cut. The books at 19 and 40 are repetitions of

| Observer | Six consecutive postings, repeated |
|---|---|
| 19 | receive from 8, collect, receive from 8, pay 8, receive from 8, collect |
| 40 | receive from 23, pay 23, receive from 23, collect, receive from 23, collect |

Here collection is a payment out of the network. Each endpoint has one incoming neighbour, which uses only one door to it per service of at most three issues. An endpoint has no grant. After each arrival it can spend the single available unit on its next visit before another arrival. Its doors advance in fixed order. The replay also checks every repetition directly. Thus at either endpoint, receipt $i$ is posting $2i-1$ in the same word across preparations, up to the shorter book. This equality omits the intermediate purchase boundaries, carried marks and any other local readings.

## Four strict enclosures

Write $I=40[415,445]$, $J=19[554,587]$, $K=40[737,776]$, $L=19[329,350]$ for the elapsed readings, with a subscript indicating X. They span 10, 11, 13 and 7 complete turns of the respective doors.

| X | Purchase | Inner interval | Outer interval | Latest outer receipt known at inner start | Latest inner receipt known at outer end | Required comparison |
|---:|---:|---|---|---:|---:|---|
| 723 | 4 | I | J | 554 | 445 | $J_{723}\gt R_{723}I_{723}$ |
| 317 | 5 | J | K | 739 | 587 | $R_{317}K_{317}\gt J_{317}$ |
| 4 | 4 | K | L | 329 | 778 | $L_4\gt R_4 K_4$ |
| 317 | 3 | L | I | 421 | 350 | $R_{317}I_{317}\gt L_{317}$ |

Each outer start precedes the inner start, and each inner end precedes the outer end. For example, at 317, receipt 554 at 19 already knows receipt 739 at 40, later than 737. Receipt 776 at 40 already knows receipt 587 at 19. The replay matches payments by directed ordinal and propagates the latest reachable receipt of each endpoint along local order and those payments. It recovers both paths in every row **from that purchase alone**, and checks the delivered marks. No clock reading is deduced from a scheduler step.

Multiply the four inequalities. The gains cancel.

```math
\frac{J_{723}}{J_{317}}\frac{I_{317}}{I_{723}} \frac{K_{317}}{K_4}\frac{L_4}{L_{317}} > \frac{R_{723}R_4}{R_{317}^2} =\sqrt{\frac{785846034875}{708397413183}} >1.013^4 .
```

At least one displayed factor on the left exceeds 1.013. If equal signed histories give equal elapsed readings for the same pair of ordinals, all four factors are one. In fact the same contradiction holds for any nonnegative common power in place of the square root, including equal rates up to fixed gains. It concerns the information used to price those intervals. A fit of the block totals without stationarity makes no such prediction about the interior.

## A control using delivered news only at 40

Keep 19 on its signed history alone. At 40 retain whether a mark from 19 above the opening 121 has arrived by receipt 3, and remember the first receipt at which the mark reaches $121+93$. Both tests complete within the first purchase at both priorities.

| X | 2 | 3 | 4 | 317 | 723 |
|---|---:|---:|---:|---:|---:|
| Above the opening by receipt 3? | no | no | no | yes | yes |
| First receipt reaching the threshold | 216 | 215 | 214 | 97 | 96 |

Here is an explicit construction on this panel. It permits common starts, a separate common finish after all postings, and even requires all postings of each purchase to precede all postings of the next. These extra ordering conditions strengthen the control. The other six observers can use arbitrary dates consistent with that order.

For each run let $a_i$ be the latest receipt of 40 preceding $19[i]$ in this order, and $b_j$ the latest of 19 preceding $40[j]$, with zero for none. Equivalently take the larger of the post-cut delivered mark and the other observer's total at the preceding purchase boundary. At receipt $j$ of 40, consider just runs having this receipt and the same two test results **to date**. An unreached threshold reveals only that it has not yet been reached. Let $M_j$ be the greater of $M_{j-1}$ and the maximum $b_j$ among those runs, starting at zero. This is a finite lookup from the allowed information. The replay checks at every receipt

```math
b_j\le M_j<\min\lbrace i:a_i\ge j\rbrace ,
```

using $N_{19}+1$ for an empty minimum. Omitting the first test breaks this bound at receipt 7. Omitting the threshold test breaks it at 98. These are controls for this construction only.

In local units divided by the fixed gain, give the receipts dates

```math
t_{19}(i)=4^{i-18662},\qquad t_{40}(j)=(2+j/30000)\,4^{M_j-18662}.
```

For the issue immediately following each receipt add $1/60000$ to its coefficient before multiplying by the same power of four. The dates increase strictly. Compare them as fractions $t_u/\sqrt{N_u}$ of the complete exposure, with the common start at zero. All dates precede the common finish at fraction one. Write $r=\sqrt{N_{19}/N_{40}}$, so $2/3\lt r\lt 6/5$.

* If receipt $i$ at 19 precedes receipt $j$ at 40, then $i\le M_j$ and $1+1/60000\lt 2r$. Even the following issue at 19 fits before that receipt at 40.
* In the reverse order $M_j\lt i$ and $(2+22440/30000+1/60000)r\lt 4$. The corresponding issue at 40 fits before the receipt at 19.

This respects every endpoint path. An incoming path to an endpoint issue must already pass through its preceding receipt. Every outgoing path from a receipt to another observer passes through an issue. The remaining finite postings and separating boundaries can therefore be placed in order between the assigned dates. The construction uses highly unequal waits and no independent lower bound on travel times. It establishes compatibility of the payment order with the two endpoint clocks. No part of the construction measures those times, establishes the stationary rates, or transfers all six other clocks across settings.

Run **python3 -IBS renew.py** beside [cycles.py](cycles.py) and [boundaries.py](boundaries.py).
