# Which of two returns reaches the observer first?

**2a and 2b · OW-03 and OW-27 calibration.** On the same input book, observer 4720 can make three different readings. One neighbour returns first, both return together, or the other returns first. At 5170 the same experiment with a variable return path gives six ties. They compare four lengths in units of one local delay. With repeatable timing they give a second interval **three times the first** on releases 4947 and 5172.

[Initial prediction](PLAN.md) · [Delay prediction](STEPS_PLAN.md) · [Native runs](acquire.py) · [Offline replay](read.py) · [An eight-state clock test](SECTORS.md) · [A second measurement](BIT.md)

## A return that can lose to either side

Use the 43 [original trials](../../THREE_CLOCKS.md) on bounded Level 202, opening 1477, placement zero and stock one. Clear 8,192 each at 732 and 2124 together. Release one unit on a fresh copy. Each worker records its own payments. A chain counts original transfers without using a simulator date.

Start with observer 4720. On the untouched copy it receives, issues and eventually receives again. Take the paths of its first two round trips from credit 330. They use different internal workers in each of the examples below. Even the complete delivered packets and signed postings at 4720 agree across these three releases for each priority.

On a separate copy give 4720 one more unit at 330 before it issues. It now starts both paths together. Keep the first intake at 4720 after departure. A tie means **two returns before the next issue**, in opposite order at opposite receipt priorities.

| Release | Payments via 4505 | Payments via 4941 | Who returns in the first intake? |
|---|---:|---:|---|
| 4941 | 10 | 2 | 4941 |
| 5166 | 10 | 10 | Both |
| 5401 | 10 | 18 | 4505 |

The complete first path is fixed. Move the same grant to immediately **after** the first issue. The second path starts one local opportunity later. On 5166 only 4505 now returns first.

## Why the comparison can work

On two closed paths with disjoint interiors, each worker on one path has exactly the same sequence of destinations as when the paths ran in series up to the first return. No worker there has been used by the other path. Each active payment therefore advances to the next recorded worker on the next eligible service. A delay of one departure at the origin lets the first payment advance two contacts before the second leaves. This predicts the first intake by comparing counts, adding two to the second count for the delay. A receipt already in before the second departure counts as first. This is an order calculation. It uses no elapsed time.

Repeat at 5170 after new receipt one or four and at 4720 and 4300 after new receipt one. Include both priorities and both cuts relative to the issue. The two paths are separate inside in 118 of 172 cases. **All 472** predictions there agree. With a shared internal worker the rule misses **66 of 216**. On 3892 at 5170 the counts 12 and 4 suggest 4945 alone. Instead both replies arrive in the first intake. A shared worker can send a different payment next.

**Which of the earlier clocks survive?** For the undelayed separate paths all three [earlier profiles](../../THREE_CLOCKS.md) give the observed ordering, as does counting receipts within three contacts. Counting only the local book ties all 118 where only 26 tie. At 5170 on 3142, counts through radii 0, 1, 2 and 3 give differences between the first two arms of 0, −1, −1 and 0. Every larger radius gives 0. Reading the tie as equal duration excludes positive coefficients on radii 1 and 2 in any nonnegative sum of these counts. These tests leave several clock choices.

## A local delay measures the difference between returns

On 17 of the 43 starts at 5170, the two paths are separate at both cuts. All 17 give identical signed books and incoming packets there on untouched trials. Call the paths via 4947 and 4945 X and Y. The four different X routes have 2, 4, 6 or 8 payments. Name them $X_1$ through $X_4$. Each name refers to one particular route.

The untreated Y route always goes from 5170 to 4945, then to 4724 and back, then to 5166 and back, then home. Call it $Y_3$. On separate trials give 4945 one unit when it receives from 5170. Both inner trips can leave together, giving $Y_2$. Give it two instead for the direct reply $Y_1$. The arrival of the payment triggers the intervention. In all 272 new trials the first intake agrees with the registered comparison.

| Reply via 4945 | With both departures together, ties | With Y delayed, ties |
|---|---|---|
| Direct | $X_1$ | $X_2$ |
| Two inner trips together | $X_2$ | $X_3$ |
| Two inner trips in series | $X_3$ | $X_4$ |

### Which timing assumptions matter?

* Count each group of departures or arrivals as a single date in the effective reading. The order within the group remains recorded.
* In 5170's units take one positive lag L for moving the second departure to the next local opportunity. Keep that lag even when a reply is already in at that opportunity. Keep the duration of each **whole** arm up to its first reply fixed across these copies. Its duration includes work at the relays. No equality of directed contact speeds is required.
* Carry X and the unmodified Y duration to the untouched trials. Take the same handling time H between receiving and immediately issuing at 5170 in the serial experiment and when forwarding the shortest return in the delayed trial. Allow the common time unit to be chosen locally.

The six ties give $X_i=Y_i$ and $X_{i+1}=Y_i+L$ for $i=1,2,3$, now writing the letters for departure-to-intake durations. Thus $X_i=D+(i-1)L$ with $D=X_1$. These ties alone leave D free.

**The extra comparison.** In the delayed trial with the shortest X, its reply is already recorded when Y leaves. The two available payments then leave in one group. Thus $D+H=L$ with the handling premise above. Each **receipt-to-receipt** interval through $X_i$ in the untouched book is $H+X_i=iL$. The Y interval is $3L$. Even $D=L/2$ with $H=L/2$ works. An instantaneous return handler is unnecessary.

| Untouched releases by example | Credits 216 to 217 to 218 | Credits 219 to 220 to 221 | Cases |
|---|---|---|---:|
| 4947, 5172 | 1, 3 | 1, 3 | 5 |
| 4513 | 2, 3 | 2, 3 | 4 |
| 3142 | 3, 3 | 4, 3 | 8 |

The numbers are in units of L. The missing middle interval from 218 to 219 has no price from these tests. On 4947 and 5172 the second fraction is $3/4$. This independently recovers the [earlier echo prediction](../README.md) using another timing premise on the same preparation.

**What would change that conclusion?** Suppose $D=L/2$ and immediate handling takes $L/2$ when the delayed grant is present but L during the unaltered trial. The same tie table then permits gaps $3L/2$ and $7L/2$ on 4947 and a second fraction of $7/10$. The table cannot distinguish those handling rules. A [separate exposure reading](../../../../../../../../openRSI/thermal/shells/SPLIT_SCAN.md) on the untreated copy could. Charging a delay to a grant before or after the issue is an instrument choice. The data do not establish elapsed proper time or a freely running clock.

**Replay.** Run `python3 -IBS read.py`. It verifies both archives, regenerates signed contacts and checks the six ties and the sector predictions. With the model dependencies use `python3 -IB acquire.py` and `python3 -IB acquire.py --steps` to regenerate and compare the 688 and 272 trials respectively.
