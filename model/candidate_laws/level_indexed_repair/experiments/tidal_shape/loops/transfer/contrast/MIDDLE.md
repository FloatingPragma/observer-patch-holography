# Can the same eleven payments date the middle stop?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1477.** At observer 233 the same signed book can require **two answers separated by one eighth** if one combination of round prices transfers. A prediction based solely on that book must miss at least one answer by $1/16$, exceeding the [target of 0.04](../../../../../openRSI/switch/transit/intake/dial/STOP.md). A change in the price combination can restore agreement. No independent duration measurement or final law follows.

## One switch and an exact error threshold

Take two [paired purchases](TWO_CLOCKS.md) on B. In the first, the three extra buyers are 0, 5 and 50. In the second, replace 0 and 5 by 29 and 46. Keep the budget and priority. Both have this entire signed word at 233, where plus means receiving and minus means issuing.

    +186 +186 -284 +186 -280 +280 -186 +186 -284 +186 -280

Count from the cut. In the [expanded comparison](../../../../../openRSI/switch/transit/intake/dial/EDGE.md), assume a positive repeatable delay per directed first-service contact within a purchase, including newly occupied readers after their initial receipt. Set $K=[3,4]_{233}$, $G=[3,5]_{233}$, $f=K/G$. Write $r(u,v)=d_{uv}+d_{vu}$ and $R=r(0,5)$ separately on each purchase. Define

$$
Q=\frac{r(233,186)-r(190,237)+r(227,276)}{R}.
$$

The [integer check](middle.py) equates path sums one purchase at a time. Both have $G=8R$. On the first $K/R+Q=6$, on the second $K/R+Q=7$. Thus

$$
f_2-f_1=\frac{1-(Q_2-Q_1)}{8}.
$$

This identity needs no sharing of delays between purchases. Sharing just $Q$ gives the separation. The half-distance lower bound follows from the triangle inequality. If $|Q_2-Q_1|<9/25$, the two error bands of radius $1/25$ are still disjoint.

**The threshold is sharp.** Take a base price of 5,000 on each directed contact so $R=10,000$. In the first book increase the delay from 280 to 233 by 1,800 and decrease that from 233 to 186 by 1,800. Do the reverse on the second. These contacts occur just once each among the priced arrows and meet at the fourth close of 233. Shift that close by the corresponding amount. The reader explicitly assigns the intermediate entries and checks every strict order and price. Now $Q_2-Q_1=9/25$ and the answers are $11/16\pm1/25$. Reporting $11/16$ meets the target in both cases. This construction demonstrates a possible tie. It does not choose those delays.

A separate calculation assumes [signed handling changes at both ends](HANDLING.md), with base prices and handling shared between the two purchases. The three closes at 233 are single receipts. Eliminate the combined loop equations. Both total gaps equal $8R$ and the two middle gaps differ by $R$, giving the same one-eighth separation. This stronger sharing assumption is needed for this calculation. No external shift depending on the last payer is added.

## The return that takes an extra turn

Even the signed books of all three neighbours of 233 agree between purchases. The routes farther out differ. From receipt 4 to receipt 5 at 233, match first-service arrows through the following closes.

| Purchase | Return path |
|---|---|
| 0, 5, 50 | 233[4] → 186[11] → 149[18] → 112[36] → 149[19] → 186[12] → 233[5] |
| 29, 46, 50 | 233[4] → 186[11] → 149[19] → 186[12] → 233[5] |

For directed prices let $U=(r(233,186)+r(186,149))/R$ and $V=r(149,112)/R$. Summing the paths gives $8(1-f_1)=U_1+V_1$ and $8(1-f_2)=U_2$. The second book forces $V_2=1$. The first leaves $V_1$ free. Thus transferring just $U$ and $V$ suffices for the one-eighth difference. In fact the earlier identities give $Q_1=U_1+V_1-2$ and $Q_2=U_2-1$.

With signed handling, each path also pays $h_{149}(2)$ once. Only the longer path visits a double close at 112, where the equations force $h_{112}(2)=0$. These claims follow by checking the two lists of arrows and eliminating the corresponding price equations. The second book alone then leaves $G/R$ free. The pooled result above accounts for that additional ambiguity.

## A test of the two rounds in the 207-observer comparison

The [circuit list](../../../../../openRSI/switch/transit/intake/dial/cycles/README.md) suggests a smaller transfer test. Use either moved A or moved B as purchase zero. The same eleven entries appear at 233, including at the other priority of 27. The directed equations give $G_0/R_0=10$ and $K_0/R_0=8-U_0$. On purchase two, with extra grants at 29, 46 and 50, $G_2/R_2=8$ and $K_2/R_2=8-U_2$. Hence

$
8 f_2-10 f_0=U_0-U_2.
$

**If just this normalized sum transfers, $f_2=5 f_0/4$.** The identical signed book cannot set an exact fraction in both purchases because $f_0>0$. Conversely, if the fraction stays unchanged then the normalized sum must increase by $2f_0$. This comparison does not require the detour price to transfer.

For instance the three proposed fractions $3/5$, $5/7$ and $8/13$ would give $3/4$, $25/28$ and $10/13$ respectively on purchase two under transfer. At any of these starting values no common answer reaches absolute error 0.04 in both purchases. With uncertain transfer the same exclusion holds when $|U_2-U_0|<2f_0-16/25$. Which sum the observers would measure is open.

## Can one more report distinguish the answers?

The mark of 50 at 233's second receipt gives 101 on the first purchase and 96 on the second. The mark of 186 at the fourth gives 9 and 10 respectively. Thus one additional report distinguishes the two examples. A prescribed value of $Q$ would still be needed to read the absolute fractions from those equations alone.

The [forecast](MIDDLE_PLAN.md) tested this idea on the other 88 purchases in the existing archive. The earlier analysis had already used these books for other questions. Both new registrations use separate native replays. Every book agrees across registrations and traversal orders. The reader checks the marks independently from payment predecessors.

| First two reports from 50 at 233 | Later 9 from 186 | Later 10 from 186 |
|---|---:|---:|
| 86, 101 | 36 | 35 |
| 83, 101 | 6 | 3 |
| 83, 96 | 0 | 8 |

The rule predicted 9 for a second report of at least 99 and 10 otherwise. It got **50 of 88**, against 46 for a constant 10. The entire signed word stays the same throughout. Even using both early reports, the largest possible number correct for a deterministic rule on that information is $36+6+8=50$. A single additional report helps on the chosen pair but leaves many cases tied.

**What if the reader could see every earlier signed payment?** Give a predictor all the post-cut signed word prefixes in the payment past of a receipt at 233, including that receipt. Retain the reader addresses and exclude the extra grants, stocks and repair order. This retrospective control is more information than the single registered source. Group the 88 cases by exact prefix equality and sum the majority counts.

| Cut at 233 | Distinct sets of prefixes | Most correct out of 88 |
|---|---:|---:|
| Receipt 1 | 18 | 60 |
| Receipt 2 | 22 | 61 |
| Receipt 3 | 88 | 88 |

Thus through the second receipt even this comparison must miss at least 27 answers. At the third receipt every case is unique. The last line permits memorization and gives no evidence of transfer. A grant report or an independently dated entry would change the information available.

The timing extrapolation did worse. The directed equations force $G=8R$ on 35 purchases. They force the predicted $K/R+Q$ on 21. Only twelve force both and only nine also give the predicted later mark. Failure to force an equality includes cases where the equations leave it undecided. The result rules out using this pair as a universal calibration.

Run **python -IBS middle.py** for the [registered traces](middle.json.gz), orders, exact equations and alternative dates. Run **python -IB middle_native.py** with native dependencies for [both registrations](middle_native.py).
