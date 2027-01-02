# A choice after W has the clock reading

**2a and 2b · Whole Level 0 opening 5007 · bid 3 · OW-03 and [PC-001823](https://openrsi.foundation/openrsi-physics/commons/p/PC-001823/).** Worker 35 (W) can read the donor choice locally on receipt 88. W then pays 22. A single additional unit at 22 after that payment reverses the answer at W on receipt 89. Both alternatives preserve everything W recorded through its reply. The same two readings at W therefore give a perfect forecast under a fixed continuation and no certain forecast under an unrestricted one.

[Native acquisition](acquire_front.py) · [96 programs](front.json.gz) · [Standard library replay](front.py) · [Matched payments](PAID.md) · [Which payments change?](ROUTE.md) · [Live feedback at 22](DUAL.md) · [Can a fresh offer replace memory?](FRESH.md) · [Bounds with hidden memory](../../../../../openRSI/memory/SHARP.md)

## A test on local counters

Use the [same opening and grants](README.md). After clearance give one unit to 25 and clear, then one to 3 and clear. Give 96 each to 0 and 1 together. Count each worker's own receipts, issues and payments on each named link from that release. Read the signed book in order. A run of receipts before the next issue is an intake. A singleton intake has one receipt. Use both ordinary and reversed intake priority.

1. Give three units to W immediately after its receipt 39 or 40. At W, receipt 1 is single. Let X be one if receipt 45 is single and zero otherwise. The choice 39 gives one and 40 gives zero. Its closing issue precedes the later donor decision by [matched payments](../../../../../openRSI/memory/LATE.md#the-preparation-and-two-choices).
2. After 0's own issue 300, admit $a=0$ or 1 at 0. Independently vary the setting $b=0$ or 1 at worker 1 after its own issue 300. Keep b fixed within each comparison.
3. At W read Ada's latest delivered credit at receipts 87 and 88. The change is either 0 or 3. Call this change divided by three A. The measured result is $A=a$.
4. W's next issue is its 31st payment to 22. Worker 22 receives from W and 21 in the same intake. After receiving **both**, before the next issue at 22, give $C=c=0$ or 1 additional unit there. No further grants occur.
5. Score Y at W by the same singleton test on receipt 89. The lag of 44 is in W receipts. No identification with an elapsed physical duration is used.

The local evidence of the order includes W's entries 178 and 179, receipt from 22 then issue to 22, and 22's entries 265 and 266, receipts from W and 21 in priority order. In the reversed order the test waits for both. W can calculate both alternatives before the choice. A certain forecast then requires prior knowledge of the continuation or a later report of the choice.

| Change at W | c | Who pays the next intake at W | Y |
|---:|---:|---|---:|
| 0 | 0 | 22 and 28 | 0 |
| 0 | 1 | 22 | 1 |
| 3 | 0 | 28 | 1 |
| 3 | 1 | 22 and 28 | 0 |

Where both pay, W records the supplied priority. **$Y=A\mathbin{\mathrm{xor}}C$.** A choice after W's record switches the answer in all 48 pairs. For each pair, every worker's signed book through the choice and every mark journalled at W to that point agree. No function of those records can give both answers. Even a randomized forecast has worst-case error at least half if the setting can vary independently and is concealed.

## Why the table follows

The [older proof](../../../../../openRSI/memory/LATE.md#the-preparation-and-two-choices) uses a stop at receipt 88. The [payment route](ROUTE.md) and [carried marks](PAID.md) supply the two columns of that proof from the preparation. The first column has $a=0$, the second $a=1$. Through the response by W the additional grant has not yet occurred. Thus 22 has two available payments and slot 2 next. Worker 28 has one payment with slot 0 or 1 next.

* With no grant, 22 pays 13 and 21. At $a=1$, 28 pays W, which closes that group by issuing before the next intake. At $a=0$, 28 pays 15. The [next payments through 13 and 15](../../../../../openRSI/memory/LATE.md) then force 22 and 28 to pay W together.
* With the grant, the third door at 22 pays W immediately. Worker 28 is on the same paying lane. Its own grant, door and incoming payments have not changed. It joins exactly when $a=1$. W must issue on the next turn, so any later receipt is outside this group.

This uses the three-payment rule, the named funding policy and the two incoming links of W. It does not assign a duration to a service. The [extra payment at 28](ROUTE.md#why-the-funding-restriction-matters) illustrates the need to specify the other grants too.

## A longer family with the same forecast

For integer $k\ge0$ increase the initial amount at each donor to $96+6k$. Add $6k$ to every named W receipt number including launch, $21k$ to each donor issue count, and $2k$ to the ordinal of W's payment to 22. The first two marks become $319+15k$ and $319+15k+3a$. Their difference and the entire table stay fixed.

Here is the insertion proof. Count alternating services just to locate two proof cuts before the probe. After 82 and 96 services the same lane is next, every outgoing position agrees and every available balance agrees except at the two donors. Each donor paid 21 and received 15 in the intervening block. Each paid all three on every visit through the second cut. Therefore adding six each leaves the first prefix unchanged and pays for one full extra copy of the block at the first cut, returning to exactly the former service conditions. Repeat k times. Each copy adds nine receipts and nine issues at 22, six receipts and six issues at W and two payments from W to 22. W's prefix and block alternate receipts and issues, so the shifted launch too is single. The original pulse is later than the first cut, after 30 receipts at W. All admission triggers select the same suffix events. This proves the signed books and the grouping for every k with adequate resources and counters.

The marks require a further check. Each inserted block ends after all payments in it have been received, so matches between suffix receipts and suffix issues persist. For both readings the latest included issue of 0 is **after** the insertion cut, as verified by closing the matched prefixes. Its own accumulated credit therefore exceeds all marks from before the suffix and increases by exactly $15k$. The maximum rule gives the claimed translated marks without any reset. The [computation](front.py) checks the base cases, block conditions, every shifted admission and the full words of all 38 workers for $k=0,1,4$.

## Which records bound a natural return?

Fix k, b and priority. Weight the initial timings and donor choices so $(X,A)$ is uniform. Treat these weights as supplied. Up to the decision the entire signed prefix at 22 is the same for either A given X. **Entry $118+18k$ at 22 is a receipt if $X=1$ and an issue otherwise.** Thus a controller with just that book can distinguish exactly the two X classes among these four cells. The carried credit of 0 at 22 at the end of the intake is $321+15k+a$ in the native diagnostic. This value does not occur as a foreign mark in 22's ordinary signed book. Distinguish access to such an extra report from merely identifying the paying neighbour.

Write $g_{xa}=P(C=1\mid X=x,A=a)$. The implication above gives, on the ordinary continuation,
$$
 P(Y=1\mid X=x)=\tfrac12(1+g_{x0}-g_{x1}),\qquad
 J=P(X=1,Y=1)=\tfrac14(1+g_{10}-g_{11}).
$$

* Any fixed function of 22's signed prefix gives $J=1/4$. The same holds with private randomness independent of A given X. A shared program or a side channel correlated with A need not obey this restriction.
* Stop separate copies after the choice at 22 and before the next issue. Compare records of X at W, A from W's two marks and C from the laboratory's admission record. On the [second registration](DUAL.md), read A from the increase in 11's mark at 22 instead. These are separate experiments. Neither reader is credited with both foreign clocks. Match ordinary continuation through this choice. A bound $|g_{10}-g_{11}|\le d$ gives $|J-1/4|\le d/4$, sharp by choosing the difference to be either sign of d. This comparison needs no observation of Y and no assumption about a fresh random source after the midpoint. For estimated rates use joint uncertainty limits and allow for mismatches of the stopped population. The archive enumerates designated programs, without a physical random sampler or an empirical confidence claim.
* Even **all three fair pair tables** for $(X,A,C)$ fail to determine J. Give each even parity triple weight $\theta/4$ and each odd one $(1-\theta)/4$. Each pair has four cells of mass $1/4$. Conversely, fixing the weight of 000 forces its three neighbours by the pair sums, then all remaining weights by the same rule. This exhausts the possibilities, $0\le\theta\le1$. Now $P(X=1)=P(Y=1)=1/2$, while $J=\theta/2$. The third comparison matters. These distributions are realizable by correlated grant schedules on the enumerated runs.

This is a test of the specific two-return contribution to a stationarity inequality. Its other paths can compensate for a missing contribution. In particular, the last example changes J with the marginal inequality still satisfied. Establishing the transition given *every hidden past* needs [stronger controls](../../../../../openRSI/memory/SHARP.md). The clock here belongs to a driven protocol. Converting the lags to equal physical times, calibrating fresh preparations, and assigning a rest energy to a freely persistent body at W all remain open.

## Reproduce

Run **python3 -IBS front.py** here for the archived check. Run **python3 -IB acquire_front.py** with the reference dependencies and C compiler to compare a fresh native acquisition. The latter uses a separate reader registration at W in place of 11. It compares all compact opening, preparation and release books with the original registration and checks both traversal orders at each priority. The archive stores one row per program after these checks. The raw digest covers the dictionary of compact words, programs, initial credits, four intervention cuts, book indices, the diagnostic at 22 and W's actual journal of delivered Ada credits. The predictor reads only the two specified journal entries and the continuation setting. The other records audit its premises and score it.
