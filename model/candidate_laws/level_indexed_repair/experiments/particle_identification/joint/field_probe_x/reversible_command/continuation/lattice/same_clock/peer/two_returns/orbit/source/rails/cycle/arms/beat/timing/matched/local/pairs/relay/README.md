# An echo brackets the deferred payment

**2a and 2b · Level 2 and bounded Level 202.** H’s 449th issue to D reaches [the same D receipt](../DEFERRED.md) in both budget trials. When H starts with 533 extra units, that issue falls strictly between **two consecutive entries at C1**. This is a local ordering result. One proposed conversion to elapsed time fails on the forward-priority patch.

## One echo, two positions

Use the [existing books](../cut.json.gz). P sends with credit 782. M hears that date at its receipt 222. P first hears M222 back at P788. Match the following directed payments by ordinal, pooling the books.

| Outward | Back |
|---|---|
| P → H 447 | M → C1 75 |
| H → C1 447 | C1 → H 197 |
| C1 → M 196 | H → P 450 |

H hears the echo from C1 **after** issuing to D with 534 units and **before** issuing with 533. With 533, C1’s entry 1181 sends that echo and its very next entry hears from H after the issue to D. P has already paid H for the 450th time, after its receipt 787. P’s next receipt, number 788, follows the issue to D.

The table gives the last entry necessarily before H’s issue and the first necessarily after it. Count both issues and receipts from one.

| H funding | P entries | C1 entries | M entries |
|---|---|---|---|
| 534 | 2129 to 2138 | 1175 to 1182 | 440 to 449 |
| 533 | 2135 to 2138 | 1181 to 1182 | 446 to 449 |

The [reader](check.py) follows every local ordering and matched send to receipt in all twelve books. Reachability gives sharp bounds for these comparisons. An unrelated entry can be put on either side in an ordering consistent with them. No service counter supplies elapsed time.

## A clock comparison that can fail

Try one tick per P receipt, strictly ordered events, and the same nonnegative H → P transit for two successive messages. H’s issues to P, C1, D and P again would span three equal intervals **if** we also assign equal time to each successive issue. Calibrate the total using P’s 9th and 10th direct receipts from H on the [full release](../pairs.json.gz). One joint cycle later payments 449 and 450 have the same gap. It is two P ticks on Level 2, three on the patch with forward priority and one with reverse priority.

On the forward patch those two arrivals are at 785 and 788. Equal thirds put the D issue at $785+2$ minus transit, **at most 787**. The short-budget ordering requires **strictly after 787**. For any common transit $d$, its fractional position $f$ must obey $f>(2+d)/3$ in this trial.

The earlier turn permits equal thirds. The later discrepancy excludes the combined assumptions in four of 32 budget records. Keeping C1 at one third and putting D at either three quarters or five sixths fits both turns on **all 32** with transit 1/12 tick and other delays free. These are example assignments. The reader fixes P’s receipt dates, checks every path between fixed dates and allows intermediate events anywhere strictly between them. Even with all other event dates fixed, strict slack around one issue allows a small shift unless a further timing relation binds it.

Run `python3 -IBS check.py`. This comparison reuses one archive for both budgets and another for the earlier full release.
