# One reference signal between two returns

Observer 195 can distinguish two preparations that gave it identical local books in the [unassisted release](../README.md). In each trial 195 first paid 240 and received its reply. On a 354-grant preparation, a separately funded signal then reached 195 **before** its second science return. With one more grant originally admitted at distant 1091, the same signal reached 195 **after** the second return.

| Original dose | First receipt at 195 | Second | Third |
| --- | --- | --- | --- |
| 354 | Science from 240 | Reference from 152 | Science from 242 |
| 355 | Science from 240 | Science from 242 | Reference from 152 |

## Both signals have a witnessed start

The buyer released its single payable job. Its actual payment to 240 opened a one-grant escrow **at 240**. The native doors then paid the original reply to 195 and launched the reference through 197. The reference traveled along a separately commissioned 51-payment route ending in 152→195. The archived books match both sides of every payment. After removing the reference, **every observer retained every original science word through the second return**. The two paths shared only 240 and 195 during this interval. The comparison used the order of payments in 195’s own book. Its observer clock required no synchronisation with the remote admission at 1091.

Commissioning was part of the apparatus. After the original preparation, the laboratory added 46 residents to vacant reference stations and bought 50 payments to align doors. It collected those 50 payments immediately, leaving the rest of the preparation in place. The buyer received no alignment payment. The extra escrow grant paid for a single reference pulse. After 195’s second outbound science payment, the reference and the second returning science payment were collected at 195 before they could start a further journey. The common-start archive records all installation payments, grants and collecting registers. An untriggered escrow leaves the original science receipts intact. [Common-start books](common.json) · [Registered comparisons](PLAN.md)

## What changed under control

Reversing the within-lane visit order reproduced every recorded word under ordinary service. The same mounting, grant and shared starting payment also allowed a decisive control. After the branches separated, the laboratory temporarily held one branch while the other paid. **Either arrival order was then possible on either dose.** All science and reference tickets, including their payers, survived. Only their relative order at 195 changed. Thus the first table measures a preparation-dependent ordering under the stated service opportunities. Whether the signal has transferable duration under a physical observer-clock calibration remains open. These receipts alone assign no period to the science returns. Questions 2a and 2b cover the local comparison and the bilateral record of its common start.

A second installation at 54 tested the detector independently. The laboratory opened the two branches together at a supplied release cut. Science alone gave 240 then 242, the reference alone gave 152, and both suppressed gave an empty book. The active trials replicated the table on both doses. This installation required 46 new residents and 32 door-alignment payments. The locally triggered trial above removes that supplied start coincidence. [Independent-source books and dark controls](receipts.json)

## What the order determines about duration

Start 195's interval on its first science return. Suppose its delay to the reference arrival is transferable and choose that delay as one unit. Then its next science return takes less than one unit on 355 and more than one on 354. **Every pair of durations on those two open intervals fits all the ordinary race records**, even if each of the reference's 51 issues and 51 receipts is required to have the same date on both copies.

To check sharpness, join the two causal orders at those 102 events and the four signed events of the initial contact and first reply. The resulting 314 distinct events admit a linear extension. The actual receiver words put its first return, the 355 second return, the reference and the 354 second return in that order. Assign any desired strictly ordered dates 0, a, 1, b to these four events. Interpolation along the extension gives strictly increasing dates to every intervening local entry and every matched transfer while preserving all shared dates. For example, both (a,b) = (0.999,1.001) and (0.1,10) work. Thus the strict ordering survives, and the books alone supply no positive lower bound or finite upper bound on the difference in these units.

Allow a separately dated reference and the books even admit equal science intervals. A science interval of one on both preparations fits with reference delays of one half and two. The measured payer ordering is the same in all these reconstructions. [Exact clock constructions](durations.py)

Run `python3 -IB read.py` for the standard-library reader. For native reproduction, run `python -IB acquire.py` and `python -IB common.py` in the reference law’s NumPy environment. Each acquisition compares all newly produced books with the committed archive.

Run `python3 -IBS durations.py` to check both date constructions.
