# Two passive signals reverse order at two listeners

**2a and 2b · OW-26 and OW-27.** At 4437, the first six postings predict which of two as yet unsent signals will arrive first both there and at 4429. The listeners always see opposite orders. Moving one stored unit changes both orders. This rules out a change of emission times alone with stationary delays. In the [second experiment](FIXED_SUPPLIERS.md) even the sequences of first suppliers stay the same.

[Search plan](TWO_ORDERS_PLAN.md) · [Search](order_search.py) · [Native predictions](TWO_ORDERS_NATIVE_PLAN.md) · [Acquisition](acquire_two_orders.py) · [Archive](two_orders.json.bz2) · [Exact replay](two_orders.py)

## What 4437 predicts

Use the bounded Level 202 [listener preparation](LISTENER.md), seed 1477, stock one except for 265 vacancies, low purchases and twenty common units. Give one unit to a remaining vacancy, 4650 in C or 4646 in B. Neither purchase triggers an issue. Use placement **571332**. Fund only 4025 with 90 units. There are no further grants. Observe thirty complete triples of issues there including the intake after the last triple.

S is the first issue at 3834 to 4033 with bit 16. T is the second issue at 5546 to 5317 with bit 8. Call the listeners H = 4437 and D = 4429. The clock of each is its own posting count from launch, counting every payment in either direction. The table gives the first receipt of each mark as **(S, T)**, with an outgoing payment strictly between them.

| Did H hear 4646 by posting six? | Arm | H | D |
|---|---|---|---|
| No | C | (49, 53) or (50, 53) on reversed priority | (27, 25) |
| Yes | B | (51, 49) | (27, 31) |

At H the respective payers are 4228 and 4646, at D they are 4220 and 4642. Neither listener supplies a marked predecessor to the other's first detection. Match each incoming posting to its outgoing payment. Follow every earlier incoming payment carrying that mark at each sender. Each search reaches exactly the stated source issue. For the predictor, follow **all** preceding local postings and their incoming payments backwards from each of the two emissions. Both searches include H's sixth posting. This is a fact about payment ancestry. The predictor need not know the launch times.

The complete signed words and incoming payer, mask, knowledge and page fields agree between arms through posting two at S and four at T, including the two sends. Neither source has received either mark before its send. D agrees through posting 24, then sees bit 8 only on C at posting 25. The agreement concerns the recorded fields. The time from one source to the other is free.

## Why an arbitrary emission lag fails

Give each arm its own emission times in a common stationary description. Write $r$ for T's emission time minus S's. Let $s_u,t_u$ be the two fixed delays to listener $u$. S first means $r>s_u-t_u$. Thus
$$
 s_H-t_H<r_C<s_D-t_D,\qquad
 s_D-t_D<r_B<s_H-t_H .
$$
The two thresholds cannot be in both orders. Independent strictly increasing display functions for each listener in each trial preserve this contradiction. The proof only requires the separated detections to be strictly ordered in the proposed dating.

Equivalently, a fixed nondecreasing response at each listener to **one common scalar lag** cannot produce opposite switches. Allowing separate nonlinear functions of the two absolute epochs is more general. For example take both emissions at 0 then both at 1. Give S and T arrival functions $2+3x$ and $3+x$ at H and exchange them at D. These increasing causal functions on that interval give both orders. A phase dependence inside a response needs a separate test.

## How much variation can a change of route explain?

Here is a more restrictive calculation. At each station retain every supplier of a mark from its first receipt up to the next issue, then follow that rule recursively. These are sequences of addresses, with several alternatives possible. Price each directed transfer by a fixed positive cost. Take the least sum on the retained sequences. Supply an arbitrary emission lag in each trial. The question is whether these sums reproduce **just the four signs**.

S uses the same routes in both arms. The nine transfers to H and each of the three paths of thirteen to D share six transfers to 3828. One D path shares eight. T has the common start 5546, 5317, 5088, 4865. In C continue to 5084, 4861, 4642 and then either to D or through 4433, 4646 to H. In B continue to 4646 and then either to H or through 4433, 4642 to D.

For each arm subtract the T minus S gap at D from that at H. Subtract the B result from the C result. Both lags and all S prices cancel. The result is the price of
$$
 4642\to4433\to4646\to4433\to4642.
$$
It is the sum of the four absolute arrival gaps in that calibration. No duration for this circuit was measured.

Normalize prices to $[1,c]$. Arm B requires $s_H-s_D-t_H+t_D>0$. Cancelling shared edges gives at most $6c-8$ on two D choices and $4c-6$ on the third. If the three D sums must tie the latter bound applies. Equal emission epochs also require $7c>13$ from D in B. The resulting strict lower limits are sharp even for reciprocal prices.

| Assumption | Infimum of $c$ | Put price $c$ on these edges in both directions, one elsewhere | Both lags |
|---|---|---|---|
| Least D sum | 4/3 | Last three S to H and last three T to D in B | 5 |
| All D sums equal for S | 3/2 | Last S to H and last three T to D in B | 9/2 |
| Equal emission epochs | 13/7 | All seven T to D in B | 0 |

The [reader](two_orders.py) checks the optimal path sets, signs and circuit identity exactly at each limit and halfway from there to two. The same minimizers at both ends minimize throughout by linearity. Every intermediate price above the limit gives strict signs. These are conditional fits of the signs alone. An interpretation as travel times requires further evidence.

## Search, controls and domain

[The search](order_search.py) propagates a distinct passive label from every even origin using the earlier [listener archive](listener.json.bz2) for the common preparation. It records the number of local issues before each newly acquired label. A strict inequality is exactly a separation by an issue. Equal acquisition lists at all sites on all eight subsets of {4230, 4646, 4650} give identical tests. Count once per pair of distinct lists, unordered pair of loads and pair of oppositely switching listeners. These are candidates before requiring shared originating issues or realizable placement.

| Turns | Origins acquired somewhere | Distinct lists | Candidates |
|---|---|---|---|
| 20 | 221 | 32 | 0 |
| 30 | 236 | 52 | 83 |

This screen selected the signs and sites. The native predictions were recorded after selection. Run `python3 -IBS order_search.py` and `python3 -IBS two_orders.py`. With the project environment run `python3 -IB acquire_two_orders.py` to rebuild and compare all native records, including both traversals. Each arm tests 90 and 108, then 90 with all fifty remote vacancies filled. Both receipt priorities and the control muting bit 16 are included. The two traversal directions give identical archives. Muting leaves the payment words identical after erasing that bit, including T's readings.

The following argument applies also to [placement 533557](FIXED_SUPPLIERS.md). Among the 59 vacancies, only 4230, 4646, 4650, 4232, 4640, 4652, 4236, 3838 and 4654 need to be kept in the preparation. The other fifty have no postings in the comparison window. Filling any subset leaves each at or below the issue threshold until an incoming payment. At a first different posting it would need an already changed payer or an earlier receipt, both impossible. At 4025 the first 90 issues always have sufficient funds for each triple with any launch grant of at least 90. Earlier receipts there can only add funds. Thus the same induction preserves all payment words for every such budget. This result is about payments during the stated window. A balance read directly at a funded site could differ.
