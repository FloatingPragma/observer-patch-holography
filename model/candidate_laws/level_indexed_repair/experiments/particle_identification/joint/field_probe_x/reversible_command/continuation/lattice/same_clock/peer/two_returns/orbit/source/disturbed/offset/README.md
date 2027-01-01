# Two payments move a reply in opposite directions

**2a and 2b.** On P's 48th receipt from H, P pays two neighbours out of its own holdings. At one placement H learns a report from X **one count later** on its P receipt counter. At the other H learns it **one count earlier**. P's cost increases by two in both cases. H measures the same three-contact round trip on every report.

| P | H | Extra recipients in order | Dates at H before the change | Dates on the changed release |
|---|---|---|---|---|
| 662994 | 662999 | F, H | 86, 94 | 87, 95 |
| 1728332 | 1728345 | F, S | 85, 93 | 84, 92 |

These examples use [E30](../SINGLE.md). The [prediction](PLAN.md) covers E30, G43 and J33 at both bounded Level 202 placements. The six earlier releases supply the controls. Each new release repeats one through 48 and pays one, two or three doors consecutively before resuming. The first and third choices leave both dates fixed. All 36 later reports on the 18 new releases agree in residue, six later, six earlier and 24 unchanged. Compare modulo eight because a report can move across the window edge.

## Which count changed?

P counts receipts from H. Each ordinary exchange gives one to H from P. During the command, P gets none. Write h and s for the additional payments from P to H and S. The [payment replay](verify.py) verifies at every ordinary close through 104 that H's P count has advanced by h relative to P's H count after the command. Each of these numbers refers to that observer's own book.

Before the command P takes [ten intake totals and at most one S bit](../README.md) on turns 31–40. Call the inferred advance a. Let q₀ be H's one X report at counts 9–16. Use the doors P will pay to predict two further readings.

* On P's ordinary turns, S advances to $a+s$ modulo eight. S receives the extra payment before its next ordinary service. Its previous issuing order is unchanged and the later saturated drive persists. This supplies the same extra unit as a grant at S for the payment strip. We check the strip itself on turns 63–104, the independent ten-turn reading on 63–72 and all eight lag-three agreement signs starting 80 turns after P first heard S.
* For H's reports on counts 81–96 the prediction is $q+a+s-h=q_0$ modulo eight. The additional H payment increases the count at which H learns a given reply. The additional S payment advances the reply relative to P's ordinary exchanges. The received X marks check the return correspondence itself. Dropping either term misses both dates on each release where the term is one.

For one payment only F changes. For two payments only one of h and s is one. For three payments both are one. The last case changes the S strip even though H's dates agree with the control. The [360-issue purchases](../../../../COUNTS.md) on disposable copies immediately before and after the command cost one, two and three extra fresh units respectively, as expected from P's balance. The change in cost alone cannot specify the date shift. The count between a matched pair of messages is also distinct from the date of a report.

## Replay

Run **python3 -IBS test_offset.py** here. It checks 348,228 delivered payments on the [new histories](books.json.gz), both passive readers, 36 purchase copies and the six [earlier controls](../single.json.gz) for the comparison. In the [native environment](../../../../README.md#replay) run **python3 -IBu acquire.py** for both work orders. The mounted command, early calibration and saturated drive are supplied. No travel duration, redshift or metric is inferred from this finite clock comparison.
