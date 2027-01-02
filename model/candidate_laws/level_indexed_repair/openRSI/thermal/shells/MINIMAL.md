# The minimum cost of three replies from 10 to 3

**2b · Conditional result for the [seven controls](SEVEN_PLAN.md).** On the cleared command-zero opening, **23 units at 10 are necessary and sufficient** to distinguish three messages at 3 with one common total. With that budget 3 can decode by its **23rd posting** using the payer, or its **24th posting** using just receipt and issue signs. Both are earliest possible for their respective readings. If 3 reads just one posting with its payer or destination, the earliest such posting is **25**.

Use opening 1486 at 113/118 with command, route and shift zero. Begin after a clearance restoring the next doors in [the complete-turn calculation](CYCLES.md). Both priorities are checked separately. Give 10 a positive integer batch. After any service at which it makes one or more payments, it can immediately admit any nonnegative integer amount. It may skip opportunities, change the batch sizes and use any number of batches. Only 10 receives grants. Each message spends the same total. The reply starts at an agreed cut. Observer 3 gets its ordinary book with no interior cuts, deadline, notice of silence or view of 10's spending. The result is about the comparison after the purchase. It does not change an earlier reading.

## Three ways to read the reply

Take batches 18, 4, 1. The pairs below specify **payment counts at 10**, since the reply began. Admit 4 immediately after the first listed count and 1 immediately after the second. All these counts occur at service boundaries. Observer 3 counts postings starting at one. In each column of schedules choose the row for the intended answer.

| Answer | Triggers for earliest full reading | At 3, postings 18 and 23 | Triggers for signs | Signs at 18 and 24 | Triggers for one posting | At 3, posting 25 |
|---:|---:|---|---:|---|---:|---|
| 144 | 23, 31 | receipt, from 8 | 23, 31 | receipt, issue | 23, 30 | from 8 |
| 147 | 25, 31 | issue, from 8 | 25, 31 | issue, issue | 25, 31 | from 10 |
| 150 | 23, 30 | receipt, from 10 | 25, 30 | issue, receipt | 25, 30 | to 10 |

The three columns use separate codes. Only the signs column uses the original forecast. The other two are further predictions from the [service recurrence](warning.py). The first receipt at 3 is from 10, so a comparison of the code at posting 23 with the first posting works under either priority. Each book at 3 has 13 receipts and 13 issues.

With variable batch sizes two batches also suffice. Start with 21, 18 or 20 for answers 144, 147 or 150 respectively. Admit the remainder of 23 after payment 29, 25 or 27 respectively. The readings at 18 and 23 are then (receipt, from 8), (issue, from 10) and (receipt, from 10). One batch gives just one schedule at a fixed total.

## Exhaustion of all smaller budgets

Run **python3 -IBS minimal.py**. The [finite proof](minimal.py) uses the same signed posting rules and starting doors as the control. Start separately with every grant from 1 to 23. Advance to the next service at which 10 pays. Branch over every addition from zero through the remaining budget, including when this payment has just emptied all stocks. On a branch reaching clearance without a further payment at 10, save 3's book against the amount actually used.

For a fixed priority two branches have the same set of possible future books at 3 whenever they have identical stocks, next doors, next active side, amount already admitted and book at 3. The carried endpoint marks do not enter any payment or intake rule, so they may start at zero. No hidden decision needs to be inferred from 10's earlier book. The search permits every next grant at every opportunity. Conversely, any path can be scheduled by listing its positive grants and the cumulative payment counts at 10 that triggered them. These counts strictly increase. If a service contains several payments, every release at its closing boundary is equivalent to a single admission of their sum.

Keep only the least number of batches reaching each such key. The finite enumeration closes on **1,311 keys per priority** and gives the following counts of distinct full books at 3.

| Common total | Distinct books per priority |
|---|---:|
| 1 through 19 | 1 |
| 20 through 22 | 2 |
| 23 | 6 |

At 23 the six books require respectively 1, 2, 2, 3, 3 and 3 batches at minimum, in sorted order. There are four sign strings. Through posting 22 only two full prefixes occur. Through posting 23 only two sign prefixes occur. Every individual position through posting 24 has at most two possible codes. The schedules above attain the resulting bounds. These checks use the reduced recurrence. They make no claim about extra grants elsewhere, other starting doors, external timers or release opportunities unrelated to payments at 10.
