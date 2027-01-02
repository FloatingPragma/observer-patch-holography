# Two local questions predict another observer’s next marks

**2a and 2b · OW-03 and OW-30.** Buyer X predicts when detector U will see **0011** or **1100** instead of alternating marks. X needs two yes/no answers. It reads no time at U, no source label and no balance. On two bounded Level 202 patches the forecast works on all 96 openings each. On the complete Level 5 sphere 10 later forecasts fail. The laboratory selected the two questions and their decoding table retrospectively on the [passive releases](PASSIVE.md).

[Reader](six_receipts.py) · [Passive records](passive.json.gz) · [Pulse comparison](TURN_PAIR.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=six-receipts)

## The forecast

At X (65176 or 2036) count receipts from one. Did receipts **14 and 15** come without an intervening payment out? Ask again for **17 and 18**. Record a yes as 1.

At U (65180 or 2034), interleave receipts from P and S and write 1 when C also paid in that intake. The [station table](RETURN_PATH.md) gives the numbers. Read four marks starting at P's ninth payment. These count intakes in U's book. Converting them to elapsed time needs a separate calibration.

| Answers at X | Predicted marks at U |
|---|---|
| 10 | 0011 |
| 01 | 1100 |
| 00 or 11 | 1010 or 0101 |

The last forecast leaves the fast phase open. Either answer alone is ambiguous. X's closing record precedes the later reading in the shared history. Follow an actual payment X → C and the next C → U payment after that receipt, matching both ends by link, ordinal and carried data. The second receipt is at U before the ninth P intake. No new message from X is required.

* On each Level 202 mounting, all 96 forecasts hold. The same four marks repeat starting at P's fifth, seventh and ninth payments. Both receiving priorities agree. The mountings repeat the same designs.
* On Level 5 all 96 earlier words at P's fifth payment agree with the rule. At the ninth only **86** forecasts survive. All five slow words have turned into 1010. Five fast cases have an incomplete alternation. Requiring the exact earlier word, including the unpredicted fast phase, leaves 69 of 96.

**How much do the two answers add?** At the ninth payment, always predicting alternation gets 91 of 96 on every mounting. On each patch X gets the other five right too. On the sphere all five slow forecasts fail and the simple guess beats X. [Extend the comparison](reader_controls.py) to four marks starting at P's eleventh payment on the patches. X now gets 80 of 96, including only two of the five slow forecasts. Always predicting alternation gets 78.

## What the six jobs measure

Group consecutive incoming payments into intakes. Score a group if its **last** receipt number is 13 through 18. Keep the entire group even if it began earlier. X then pays as many jobs as it received in the group, through different doors. Match those jobs with the recipients' books. Six jobs go through in each case.

| Jobs per burst at X | Four marks from P's fifth payment | Passive openings |
|---|---|---:|
| 2,1,2,1 | 1010 | 27 |
| 2,1,2,1 | 0101 | 27 |
| 1,2,1,2 | 1010 | 10 |
| 3,3 | 0101 | 27 |
| 3,2,1 | 0011 | 3 |
| 2,1,3 | 1100 | 2 |

Exactly **one** full three-door burst picks out the slow pattern in the first window. Clipping groups at the edges of the six receipts gives three false positives. The two yes/no questions need no clipping convention.

**Why the count works.** Under the repeating exterior conditions of the [finite calculation](RIM.md), the 42 compatible continuations give [14 different four-mark price sequences](CLOCK_BILLS.md) including rotations. Reconstruct each job count from its price. On all 14 sequences the four capacities at X have $n$ threes, $n$ zeros and $2-n$ each of ones and twos. U changes after two marks exactly when $n=1$. The reader verifies this across every sequence. The additional comparison on real books tests the registration to X's own ordinals. All these releases eventually settle.

## Can this count weigh a clock?

On the [timed pulses](TURN_PAIR.md) from one opening the full-burst count is 0, 1 or 2 for zero, one or two successful launches. This holds even when the second attempt fails. On the active settings it has the same 1 to 2 ratio as the two lowest sampled frequencies **if** clock intervals transfer.

There is a calibration trap. Assign any price $g(k)$ to a capacity of $k$ jobs at one mark. Over four marks of the enumerated cycles its total is

$$
2[g(1)+g(2)]+n[g(0)+g(3)-g(1)-g(2)].
$$

The excess from **any** such price with nonzero contrast doubles from one to two full bursts. Ordinary linear work has zero contrast. And on 27 passive openings U gives 0101 while X has **zero** full bursts. The frequencies therefore have no universal energy assignment by this count. The next test is to capture usable work from the same free signal without selecting the purchase phase, including these 27 controls. The [return times](RETURN_PATH.md) also distinguish the launch itself from later free service.

Run `python3 -IBS six_receipts.py` here. This checks the finite enumeration, both local questions, the payment matches and all 12 pulse instructions on each mounting with both priorities. Run `python3 -IBS reader_controls.py` for the comparison with always predicting alternation and the later window. No date is read from the simulator.
