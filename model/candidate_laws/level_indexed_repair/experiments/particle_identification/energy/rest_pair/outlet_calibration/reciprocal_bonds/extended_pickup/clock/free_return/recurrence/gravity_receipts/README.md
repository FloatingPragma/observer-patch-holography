# Can observers 5 and 7 use their three paid doors to date the same flight?

Each independently purchased first issue correctly identified the next door on the gravity team’s actual Level 202 flight. Treating the doors as equal periods failed the teams’ shared-date comparison. A second archived flight rules out **every positive duration assigned once to each door of each observer**, even if the two observers have different assignments and may refit their origins and rates for each flight.

## Eight purchases on the science receipts · 2a and 2b

Use the gravity team’s q97 window with (0,1,4) grants at (5,12,25), then launch one grant at 7. Both native service orders reproduced the original 68 transfers. Pause on each of the first four received payments at each observer. The following purchases came from fresh copies at those exact local receipts. [Registered comparison](PLAN.md) · [Gravity team’s prior event-order test](https://github.com/FloatingPragma/observer-patch-holography/commit/6ceea3cc24) · [Signed purchase records](books.json.gz)

| Observer | Local receipt credits | Issues already made at those receipts | Door sold on the next issue | Counterparty signing the purchase |
| --- | --- | --- | --- | --- |
| 5 | 147, 148, 149, 150 | 243, 244, 245, 246 | 2, 0, 1, 2 | 0, 12, 14, 0 |
| 7 | 94, 95, 96, 97 | 94, 95, 96, 97 | 1, 2, 0, 1 | 16, 18, 0, 16 |

Each purchase cost one payment gross. With the arrival present it needed zero fresh grants. With that grant parked, the receiver refused the job until supplied one independent grant. Both purchases sold the same door and left the entire continuing science journal identical to the untouched flight in all sixteen comparisons. The successful purchase performed the next science transfer. Adding an extra grant while retaining the arrival changed all eight continuations. The experiment therefore preserves the measured flight on the specified matched copies. [Native acquisition](acquire.py) · [Record checker](read.py)

The complete pages at each home show one issue between every pair of consecutive receipts. This fixes winding even at the wrap from door 2 to door 0. Take each first receipt as the local phase origin. In equal thirds of a turn both phase records are then 0, ⅓, ⅔, 1. Denote their three positive advances at 5 by $(x,y,z)$ and at 7 by $(u,v,w)$. The recorded order gives $xw>(u+v)(y+z)$ as the condition for one offset and one constant conversion at each home into common strictly ordered dates. Equal thirds give 1/9 on the left and 4/9 on the right.

For any stationary positive door weights, normalize each home’s complete turn to one. The same inequality reduces to **$x+w>1$**. The measured $x$ is 5’s door 2 and $w$ is 7’s door 0. No common assignment by door number works, even if unequal. The two issues *do* go to the same counterparty, observer 0. Giving each issue to 0 a share 3/5 and each other direction 1/5 passes this flight, with relative scales strictly between 2/3 and 3/2. These shares were chosen after seeing the tickets.

## Does that calibration transfer?

Among [436 archived independent launches](https://github.com/FloatingPragma/observer-patch-holography/commit/6ceea3cc24), 22 deliver four receipts at both homes. Reading each launch’s first four receipts at each home, the 3/5 rule permits common dates on 17 and fails on five. In one of the failures, the regional load is (4,5,5) and the single is released at 52. The relevant order reverses. Observer 7 receives at path positions 9, 77, 89 and 91. Observer 5 receives at positions 13, 15, 17 and 95. Those indices identify causally successive payments and serve only to locate signed observer records.

Let $p_h(v)$ be the proposed share of observer $h$’s one turn assigned to an issue to $v$. The two flights require

$$p_5(0)+p_7(0)>1,\qquad p_7(16)+p_5(14)>1.$$

The first requirement occurs on six of the 22 flights and the second on two. At 5 the two shares used in the inequalities sum to less than one because the third direction to 12 has positive weight. At 7 the direction to 18 likewise has positive weight. The four shares would have to sum both above and below two. This excludes constant door durations specific to each home across the two loads, including any relabelling of its doors, for an affine conversion into common dates on each flight. The second flight’s departures are read from its existing signed science pages. The independent purchases in the table were made on the first flight. [Cross-flight check](transfer.py)

Incoming contacts remain available to a clock with memory. On the first flight the two long intervals start with 5 receiving from 0 and 7 receiving from 18. On the second they start with 7 receiving from 16 and 5 receiving from 12. A reading depending on the incoming and outgoing contacts together, or an independently calibrated variable conversion into shared dates, remains a physical possibility. The purchased door sectors alone supply neither proper duration nor a universal conversion. OW-03, OW-26 and OW-27 retain their current grades.

## Reproduce

Run `python3 -IBS read.py` and `python3 -IBS transfer.py` for the cold checks. With the reference environment, `python3 -IB acquire.py` repeats the native purchases and compares their complete archive byte for byte.
