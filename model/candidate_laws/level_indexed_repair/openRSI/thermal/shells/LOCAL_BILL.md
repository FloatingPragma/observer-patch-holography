# What can 19 measure before a funding choice?

**2a and 2b · OW-26 and OW-27.** A small local payment tells observer 19 something new about the preparation. Two observers together can [identify the funding sites](GRANT_PAIR.md) on a specified menu. A separate experiment delays the choice until after 14 reports have arrived at 40. A stationary clock ratio inferred from the **final** counts then gives incompatible predictions for the **same earlier** readings. The source energy, free motion and optics remain open.

[Plan](LOCAL_BILL_PLAN.md) · [Local experiments](local_bill.json.gz) · [Delayed choices](bill_fork.json.gz) · [Exact replay](local_bill.py) · [Acquisition](acquire_local_bill.py) · [Timing on two paths](BILL_PULSES.md)

Use fresh copies after first clearance on bounded Level 202 opening 1486, command, shift and route zero, thresholds 113 and 118. Write grants in order $(3,10,8,23)$ and count new receipts L at 19 and R at 40. A grant buys a unit of spending capacity under the [service rule](../../../SPEC.md#opening-and-service). No physical energy per unit is assumed. Both priorities gave the results below and reversing traversal reproduced the records. These are deterministic tests.

## A local intervention

Just after the update containing 19's first receipt give it q extra units once. Count its issues before receipt two. No peer report or elapsed time enters the test. The unprobed signed books at 19 are identical, as are the first peer reports (121).

| Preparation | Grants | Original L, R | Issues for q from 0 to 6 |
|---|---|---|---|
| A | 520, 520, 0, 0 | 156, 156 | 1, 2, 3, 4, 5, 6, 6 |
| B | 0, 0, 182, 858 | 156, 468 | 1, 2, 3, 3, 3, 3, 3 |
| C | 536, 424, 0, 80 | 156, 180 | 1, 2, 3, 4, 5, 6, 6 |
| D | 532, 428, 1, 79 | 156, 180 | 1, 2, 3, 3, 3, 3, 3 |

For q at least three the first triple issues to doors 1, 2, 0. Door 2 pays 8. On B and D, 8 can pay 19 again on its very next visit, closing the interval. On A and C, 8 has just paid 19 from door 0. Its next two payments go elsewhere. Observer 19 gets another opportunity to spend before receipt two. The [two uninterrupted triples](../../../openwave/anchor_test/full_opening/exits/rhythm/nineteen/README.md) are a different job since they allow a receipt between triples.

The [two proposed prices](CROSSED.md#could-each-payment-carry-a-fixed-mass) give squared local energy ratios B over A of 26/23 or 26/81. Both predict equal prices across C and D. The fourth issue distinguishes C and D. It therefore measures an opportunity to spend that cannot be explained by either unit price alone.

**Change the deadline to clearance.** The first extra receipt at 19 costs exactly two extra units on any of the 90,907 complete purchases in the [paired test](GRANT_PAIR.md). The original purchase restores every stock and payment hand. One extra unit then goes to collection. A second pays 8, which pays 19 back, and the next issue goes to collection. The same increments apply if grants arrive earlier. Indeed each such sequence is legal with the extra funds present at the start. No first station can exceed another clearing sequence's final issue count, since the other stations cannot yet have sent it more and it must keep one unit. Reverse the comparison for equality. This proves invariance of all directed totals under timing changes for fixed extra grants. The **order** still distinguishes preparations.

Per priority the archive has 24 original purchases, 24 paired tests and 48 single-station tests. The count of 90,907 comes from balance and finite enumeration.

## When can an observer first tell?

Consider the two purchases $(0,0,156,884)$ and $(0,0,884,156)$. Allow either endpoint any nonnegative deposits at itself immediately after its own committed receipts, chosen from its own signed book, delivered reports and prior choices. Couple any random choices. No action on silence, idle visits or another station's observation is allowed.

**Signed entries agree through receipt 94. Reports agree through receipt 93.** To see this, start instead with just 156 each at 8 and 23. Cumulative issues at each visit equal the lesser of previous issues plus three and cumulative available funding including intakes. Increasing deposits cannot reduce cumulative issues or any directed count, since each hand follows a fixed cycle. Induct over service visits. Both relays pay full triples through visit 92, as does 23 on visit 93. Relay 8 makes at least two payments on visit 93, starting with 19. Its third, if made, goes to 3 after 40's 93rd receipt. Thus the endpoint histories and decisions agree through receipt 93.

On this lower purchase the cumulative issue counts at 8 and 23 are (278,279) after visit 93 and (279,279) after visit 94. At the visit following receipt 93 an endpoint spending less than three empties until its next receipt. If it spends three, it has issued at least 95 times in total. The return issues to 8 have ordinals 2,5,…,95 at 19 and those to 23 have ordinals 1,4,…,94 at 40. Compared with 93 baseline issues this gives the relay at least one extra intake by visit 94. It can afford cumulative issue 280 then, and its service limit allows it. That issue pays the endpoint for the 94th time before any fourth issue. Thus the signed interval is identical in either case.

The limits are attained. Without intervention 40's report at receipt 94 is 210 versus 213. Giving even one extra unit after 93 can erase the difference. Starting untouched and giving three after 94 buys four issues before receipt 95 at 19 on the first purchase and at 40 on the second. The opposite ends get three when tested separately. Two extra units buy three at either end.

## Make the choice later

Start again with only 156 each at 8 and 23. No future funding is reserved. Copy the history after 8's receipt 122 at entry 398. At this cut 23 has posted 402 entries. Observers 19 and 40 have 92 and 93 receipts. Relay 8 knows their receipts 92 and 88, and 23 knows 89 and 91. Thus the exchanges **19[2] to 40[7] and 19[80] to 40[85]** precede both funding decisions.

Now admit x at 8 and $728-x$ at 23 for $x=0,26,\dots,728$. For each x all eight signed books and both streams of delivered endpoint reports agree exactly with those from paying everything up front. They also agree when 23 receives its addition after its own receipt 123 at entry 399, one update earlier. Funding logs distinguish these protocols. The cuts specify laboratory actions, with no global duration attached.

$$
(L,R)=(144+6x/13,\ 480-6x/13).
$$

The archive stores the two prefixes and one copy per equal result. Waiting until entry 400 at 8 to give it all 728 preserves every final directed total but changes entry 401 at 8. Observer 40's first altered report is at receipt 96, from 222 to 225.

## A test of the stationary interpretation

Ask whether a single rate $k=g\sqrt{R/L}$ from the [varying branch](CROSSED.md) with fixed station gain g applies throughout each delayed purchase, including the common earlier interval. The extreme k values differ by a factor $10/3$. A reading already made in the shared past cannot take both values. The least possible worst relative error of one common ratio is $(10-3)/(10+3)=7/13$. The same test applies to a bearing sine ratio proportional to k for fixed radii if such a sight is available.

More generally, for proper emission and reception spans V and U on that prefix, write $U=kV+\Delta d$, allowing changes in path and processing delays in 40's units. At least one extreme requires $|\Delta d|/U\ge7/13$. The scalar bound is attained when the two predictions are $6U/13$ and $20U/13$. If instead the [work price](CROSSED.md#could-each-payment-carry-a-fixed-mass) is transferred to that prefix, its squared local value at 19 would have to change by **81/1082 or 541/450** between x=0 and x=728.

This rejects extending those final-count assignments unchanged to a common past. A preparation restricted to upfront grants, a later change of rate, or a different source reader needs its own test. [Order alone](CROSS_DATES.md) still admits many date assignments. The [two paths](BILL_PULSES.md) give an actual comparison of reports. Their carriage by payments does not establish a free light ray or an energy standard.

Run **python3 -IBS local_bill.py**. With the simulator environment, run **python -B acquire_local_bill.py** and **python -B acquire_local_bill.py --deferred** to reacquire and compare both archives.
