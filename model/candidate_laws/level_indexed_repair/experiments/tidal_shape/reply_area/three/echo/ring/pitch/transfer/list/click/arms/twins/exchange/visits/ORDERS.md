# Two payment orders cancel four unknown spacings

**2a and 2b · Bounded Level 202, seed 1486.** Observers 10 and 38 can use matched issues to predict which of two payments reached 8 first. A separate comparison gives a common delay from receipt intervals and two sponsor clocks if those durations are independently calibrated. Each of four workers may issue at a different rate. No comparison uses a global clock.

[New records](spacings.json.gz) · [Native acquisition](spacings.py) · [Interval checker](cancel.py) · [Order checker](orders.py)

## A prediction from the books alone

Here is an example from release 58 of the [earlier split](../SPLIT.md). Numbers count local journal entries from one.

| Sender | First issue | Next issue |
|---|---|---|
| 21 | 97 to 38 | 98 to 8 |
| 3 | 95 to 8 | 96 to 10 |
| 23 | 195 to 10 | 196 to 38 |

Observer 10 receives from 3 at entry 95 before receiving from 23 at 97. Observer 38 receives from 23 at 97 before receiving from 21 at 98. **Predict that 8 receives from 3 before receiving from 21.** Its own record gives 191 and 195.

For the proof, sort issues by service visit, then the common priority of the sender, then issue position at that sender. Every receiver records its arrivals in this order on these openings. Each sender also keeps this order locally. Thus the two received comparisons and the three pairs of ordered issues imply the third comparison by transitivity. This proof ordering gives no duration. Different receiver priorities with no common sender ranking would need a new check. The prediction uses joined books. No extra report to 8 is assumed.

The checker takes each consecutive pair of the indicated kind and all triples of such pairs, also on the reverse loop with senders 38, 8 and 10. On the 80 split records it finds 3,900 triples. In 2,594, two receiver comparisons force the remaining one by the rule above. Keeping just one of those comparisons admits both outcomes across the panel. These are repeated comparisons within releases.

If all payments arriving at any one receiver have a common delay there, the interval at 8 in the example exceeds the other two positive intervals added together. The excess is the sum of the three senders' positive issue intervals. All three receiving intervals span exactly **one receipt tick**. Treating a receipt tick as the same exact duration at all three places would therefore fail.

## Two local deposits

Use the [ten selected settings](../README.md) with both priorities and either original single. Give 21 and 38 three units each after their respective first intakes reaching 25 receipts, then five more at 49 receipts. In the other orientation do this at 10 and 3. The triggers are local. Use the original sponsor budgets of 600 each over 160 working turns, with 480 issues by each sponsor. Repeat with thresholds 37 and 61, 55 and 79, and 73 and 97.

Use the two [alternating chains](ALTERNATING.md) through 21 and 38 or their counterparts 3 and 10. In each chain two interior workers issue to both adjacent observers. Look for two ways that the same worker pays the same pair.

* The two issues are adjacent in one group.
* The two issues occur in the opposite order, with a third issue between them in one group.

Read each uninterrupted run of issues in groups of up to three, starting again after a receipt. These preparations add no units between issues in a group. Use the first occurrence of each kind at each worker. **All four workers supply both orders in all 160 records** including 120 trials with shifted thresholds. Omit the second deposit at the original thresholds and all 40 controls lack a required pair. Both native traversals agree.

## Which intervals suffice?

Use the first working issue from each sponsor in both comparisons. For each choice of pairs let $S$ be the sum of the two sponsors' local receipt dates minus their own issue dates. Let $R$ sum just the four interior receipt differences, each right contact minus left contact along its chain. Keep signs even if a pair runs backwards in a book. Set $X=S-R$ for adjacent pairs and $Y=S-R$ for the opposite pairs.

On a common duration scale with common matched delay $d$, the [two-chain identity](ALTERNATING.md#two-comparisons-with-no-common-origin) gives $X=2d+\sum_i j_i$, where $j_i$ is worker $i$'s signed interval between its adjacent issues along the chain. For each worker assume only that its opposite pair spans $-2j_i$. Local regular spacing within the two groups at that worker suffices. Hence $Y=2d-2\sum_i j_i$ and

$$
d=\frac{2X+Y}{6}.
$$

The four unknown spacings cancel separately. The identity needs neither agreement on those spacings across workers nor a prescribed lead between the sponsors. Each sponsor still needs its own issue and receipt readings on one scale. If the opposite span is $-2j_i+e_i$, the inferred delay changes by $\sum_i e_i/6$. With uncertainty at most $\epsilon$ on each of the six local intervals in each comparison, the additional error is at most $3\epsilon$.

## Which readings are supplied?

The checker fits both $d=100$ and $d=200$ to all 160 records using the [group comparison](../../../../../../../../../../../../../../openRSI/switch/transit/intake/dial/radar/inquiry/gateway/SERVICE.md). To test unequal spacings it multiplies the dates and delay by 32, increases the spacing at worker $i$ by its index in the list 19, 8, 21, 38, 23, 10, 3, 40 starting from zero, and moves the corresponding receipts by the same amounts. All local orders and matched delays hold. Each clock origin then changes independently. The weighted formula returns the correct assigned delay on every comparison. Equal weighting fails on every altered assignment. For example the first altered assignment at delay 3,200 gives $X=6,398$ and $Y=6,404$.

In 80 releases a second selection uses entirely different issues at all four workers. Use their second occurrences and the second sponsor issues. Withhold the new opposite-pair receipt interval at 8. The other intervals and the first estimate predict it exactly under both delays and both spacing conventions. This verifies the implication on **constructed times**. Measuring those intervals on an independent common scale and testing the doubled span on real clocks remain open. The native order prediction and the availability of both pairs already follow from the books.

Run `python3 -IBS orders.py` and `python3 -IBS cancel.py` here. With the simulation dependencies, `python3 -IB spacings.py` regenerates the native archive for comparison.

[Replay the two orders](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-orders)
