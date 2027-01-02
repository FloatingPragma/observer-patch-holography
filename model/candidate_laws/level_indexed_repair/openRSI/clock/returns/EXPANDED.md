# When the same signal moves past a whole round trip

**2a and 2b · OW-27 calibration · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Observer 8 registers a signal from 3. In one trial it comes just before 8 pays 19. In the other it comes after the reply from 19. The issuing history at 3 and the receiving history at 19 match across trials. On the [local timing assumptions](ONE_PERIOD.md) that reversal rules out prompt registration even with arbitrarily uneven clocks. It also [predicts the change of answer at 40](RELAY_SQUARE.md). Only the second prediction is independent of a timing model.

## The pair that distinguishes the clocks

Use zero-based rows 376 and 383 of the [new square](relay_square.jsonl.gz), trials A and B. Fix reversed priority, shift zero, route 0, instruction 1 and threshold 119 at 8. Change only the threshold at 23 from 112 to 119. Count entries and contacts from one. Use X and Y of the sponsor test and one return R.

| Contact | At 8 in A | At 8 in B | Other endpoint in both |
|---|---:|---:|---|
| X, 3 to 8, payment 20 | receive 233 | receive 235 | 3 issues at 118 |
| Y, 8 to 19, payment 39 | issue 234 | issue 233 | 19 receives at 270 |
| R, 19 to 8, payment 78 | receive 236 | receive 234 | 19 issues at 273 |

At 8, X precedes Y in A. In B only R comes between Y and X. Thus at its receipt 41 observer 40 answers **one in A and zero in B**. The [preselected rule](RELAY_SQUARE.md) and both recorded answers use the same preparations. This is a difference during the grant history. No persistence after clearance is assumed.

**Clock hypothesis.** Each station assigns strictly increasing dates to its signed entries. The date and any nonnegative hold from first arrival to registration are functions of that station's prefix. Include its priority, its local preparation at 3 or 10, all posted local grants, signed entries and every incoming pair of counter marks. An external timer, a future grant instruction or another input absent from this list changes the hypothesis. First-arrival dates are increasing affine functions of issue dates on each link. Two common early payments at each end fix these functions across the pair, as in [the original comparison](ONE_PERIOD.md). Identical strictly increasing maps on the relevant dates also suffice.

* The entire prefix through issue of X agrees at 3. X therefore has a common first-arrival date at 8.
* The entire prefix through receipt of Y agrees at 19. Its date and hold agree. Inverting the transfer gives a common **issue** date y at 8.

Let $g_A$ be the gap from registration of X to issue of Y in A. In B let $g_B$ be the gap from registration of R to registration of X. Let J be the registered round trip from Y to R in B. All three intervals are strictly positive and measured at **8 alone**. Subtraction gives the required change of hold on X,
$$
 \boxed{D=w_X^B-w_X^A=g_A+J+g_B.}
$$
In particular B must hold X longer than its entire registered round trip. This excludes prompt registration, a constant wait for X and any bound on that change at or below J. It requires no common rate for the eight clocks. If a first-light instrument actually distinguishes the arrivals, or if the issue dates of Y differ, compare the discrepancy to $(y_B-y_A)-(t^B_{\rm first,X}-t^A_{\rm first,X})$, which adds to the right side. A measured failure of the equality tests the joint calibration. The books alone give the signs and ordering.

## A sharp bound on all eight books

Keep all 1,004 earlier records and add the 512 square settings, counting repetitions as consistency checks. Use the static [equal-link construction](ONE_PERIOD.md), with common unit, light time $d=1/5000$ on every working link and at least d between successive signed entries. The target date at receipt i of 19 is $12i$, at receipt j of 21 it is $8j-6$. Let e bound both absolute date errors and W bound every hold. For this particular resolution and placement the exact answer is
$$
 \boxed{ W\ \ge\ \max\{7d,\ 8+5d-2e\},\qquad e\ge0 .}
$$
The units, resolution and flight times are chosen for this test. They are not measurements.

**First bound.** In B the round trip uses two flights and at least three local increments at 19. Each of the two additional gaps at 8 costs at least d. Thus $W\ge D\ge7d$. Even without the minimum step the strict reversal survives.

**Second bound.** Four square rows suffice. Use reversed priority, shift zero and route 1. Let M be payment 39 from 8 to 21, U payment 20 from 21 to 8, V payment 76 from 19 to 8.

| Row | Instruction | Thresholds at 8 and 23 | Receipt of M at 21 |
|---|---:|---|---:|
| 392 | 0 | 113,112 | 59 |
| 471 | 1 | 114,119 | 59 |
| 384 | 0 | 112,112 | 59 |
| 391 | 0 | 112,119 | 58 |

1. In 392 at 21, M registers at entry 117 and U leaves at 118. At 8, U registers at 229 and V at 230. From registration of M to registration of V costs at least $3d$.
2. In 471 V has the same issue prefix at 19 as in 392. Its registration at 8 can be earlier by at most W. It registers at entry 228, then M leaves at 229.
3. In 471 and 384 the whole receiving prefix of M at 21 agrees. This equates its date and hold, hence its issue date. In 384 and 391 the whole issuing prefix of M at 8 agrees. Therefore in 391 M registers at least d after that common issue date.

Thus receipt 58 in 391 is at least $5d-W$ later than receipt 59 in 392. The two target intervals allow at most $-8+2e$ for that difference. This proves the second bound.

**Attainment.** The [integer replay](expanded.py) applies [the same date construction](one_period.py) with the rich local inputs throughout. It checks 642,241 prefix dates, 369,849 distinct matches and 26,232 target dates at each corner.

| e | W |
|---:|---:|
| 0 | $8+5d$ |
| $4-d$ | $7d$ |

Interpolate linearly on corresponding prefixes. The order, flights, hold equalities and error inequalities are preserved. The second table of dates works for every larger error allowance. This gives sufficiency on the finite books without predicting future entries.

**Why retain the incoming marks?** In ordinary rows 200 and 207, payment 20 from 21 to 8 leaves after 59 versus 58 receipts at 21. At 8 the signed histories and posted grants through its registration at entry 230 agree. If only those inputs set dates and holds, the issue dates must agree. Yet with steady 21 and a common origin they straddle its 59th receipt. No size of allowed hold fixes that restricted reader. At 8 the last incoming pair is $(37,38)$ versus $(37,36)$. All preceding inputs agree. A richer reader can distinguish them, and the first construction above works with that information available.

Run **python3 -IBS expanded.py**. For the physical comparison see [a return timed by 8](RETURN_HOLD.md). Neither an affine flight model nor a supported geometry is selected by the reversal. The earlier [1,004-trial bound](ONE_PERIOD.md) remains sharp on its stated records.
