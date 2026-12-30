# Can the work between two receipts help date them?

The [repeated acknowledgement test](load_test/README.md) now excludes a fixed positive issue weight on the busier instrument. The registered pilot readout survives ten acknowledgements with every original date fixed.

**Yes, on these preparations.** Observer 1950 receives two pilot payments per ordinary source circuit. Under the calibration below, it assigns one pilot period to a gap with one receipt and no issues. If it sends three payments to acknowledge the pilot in that gap, it assigns **2½ periods**. The same rates, origins and issue placements give a strictly ordered dating of every payment on the original recurring books and on four changed preparations.

| Preparation | Matched payments checked | Recurring origins refitted in the check |
|---|---:|---:|
| One original recurring block, all 752 active stations | 1,140 | 0 |
| Replies at 1950's 437th and 637th pilot receipts, 150 source circuits | 171,006 | 752 origins selected here |
| One reply at receipt 400, 401 or 437, each on its own preparation | 171,003 each | 0 |

### The clock comparison

Give a receipt weight 1 and an issue weight w. At each of the 752 stations measure its counts I and O per original block. For two **incoming receipts**, date the intervening interval, through the last receipt, by twice its total weight divided by I + wO. This sets the ordinary block to two pilot periods at each station. Its physical interpretation as proper duration is an input. A station's origin and the positions of its outgoing payments between receipts are still free.

We selected w = ½ on the two-reply books. An integer gives each issue a strictly ordered position shortly after its preceding receipt. The solver fixes the origins by requiring every paired payment to arrive later than its issue. It checks all local inequalities, including the boundary of the ordinary recurring block. The shortest assigned transit in this witness is 1/12,600,000 pilot period. The two neighbours 1947 and 1949 each receive a payment per acknowledgement but have no recurring rate in this window. Their extra receipts can each be dated after the preceding receipt and the paying issue.

We kept the origins, all rates and the issue-placement rule fixed for receipts 400, 401 and 437. These include opposite pilot phases. Native service at two collar widths and opposite service orders supplies the two-reply history. Removing only the added payments from each preparation gives identical books everywhere else. The single-reply comparisons use the original native acknowledgements, checked through the same 150 source circuits. The weight is an example selected using the two-reply preparation. Nearby weights are also possible since the finite inequalities are strict. [Held comparisons](HELD.md) · [Signed records](held.json.gz) · [Native restoration](../feedback/replies.py) · [Exact timing witness](check.py)

### Which clock choices fail?

* **Date every issue by its full weight immediately.** F = 62737 and R = 62742 each receive three and issue three payments per block. Their reciprocal payments require F's entry 6 before R's entry 5, and R's entry 1 before F's entry 1. From entry 1 to 6 F accumulates two receipts and three issues. From entry 1 to 5 R accumulates two receipts and two issues. The interval that must fit inside the other exceeds it by 2w/(3 + 3w) for every w > 0. The successful rule only fixes dates at receipts.
* **Give all flights an equal transit time.** Check consecutive pairs of issues at 63201, 63203 and 63159. If both flights of each pair took the same time, their arrivals would preserve the issue order. Sum the three inequalities. The destination origins cancel. The remaining required offset is 2/3 + 6w/(2 + 3w) > 0. In fact, at w = ½ at least one of the three later flights must be shorter than its predecessor by more than 32/63 of a pilot period. This is a bound under the weighted clock, distinct from a measured flight duration. [Six matched payments](obstructions.py)
* **Give issues and receipts equal weight.** At 1950, the interval between receipts 437 and 637 contains 200 receipts and three issues. At 1945, an earlier receipt precedes the payment that reaches 1950 as receipt 437. A later receipt carries 1950's acknowledgement of receipt 637. Their enclosing interval contains 103 receipts and 606 issues. At the ordinary 1945 rate, equal weights date the outer interval at 1418/7 periods, shorter than its enclosed 203. This excludes equal weights even when each station can choose its own origin and all issues can float between receipts. In general the necessary inequality is (200 + 3w)(1 + 6w) < 2(103 + 606w).

The result supplies a common reconstruction on these books, with variable flight and handling times. Which local quantity tracks an independently operated detector, whether it supplies proper time for a freely moving probe, and how to price the motion remain open. Replay with `python3 -IBS check.py` and `python3 -IBS obstructions.py`. The native acquisition uses `python -IB acquire.py` in the simulation environment.
