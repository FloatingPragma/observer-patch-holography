# Two ways to read the size of the input

**One extra unit and two produced the same first response on 62
of 66 openings.** We can still recover the full count by comparing
payments across a boundary through settlement. This gives a way to
check what the early detector misses.

These are readings on level-indexed repair v0.1. The input is a
number of funded units. A calibration to energy, an identification
of the excitation and the final law remain open.

## 2a · When does the first response distinguish one from two?

[Plan](BURST_PLAN.md) · [Books](burst.json.gz) · [Reader and acquisition](burst.py)

Take the [same trigger](SHORT.md) at observer 0 on whole Levels
1 and 2 and bounded Level 202. Use ordinary priority, stock four,
placement one and seeds 7481 to 7502 inclusive. On each opening
compare central grants of 1, 2, 3, 6, 9 and 12 units with the
ordinary continuation. Predict the first additional payments by
the neighbours of 0 from their four ordinary books, including
0's. For each grant check the first changed issue block and the
additional outlets. All 396 predictions agreed. The detector
reports this first comparison and the additional directed payments.
It does not see later traffic. All preparations were already known.

| Level and seed | One | Two |
| --- | --- | --- |
| 2, 7483 | Comparison 25, 65 to 128 | Comparison 23, 7 to 2 |
| 2, 7487 | Comparison 38, 65 to 70 | Comparison 36, 7 to 2 |
| 2, 7500 | Comparison 42, 65 to 70 | Comparison 40, 7 to 2 |
| Bounded 202, 7490 | Comparison 57, 5 to 14 | Also 7 to 18 on comparison 57 |

These are all the differences between one and two. The other
62 include the case excluded from the one-unit comparison,
Level 1 seed 7502. A single receipt triggered the experiment.
Every tested amount first added the payment from 9 to 24.
The two-unit response never consisted of two copies of the
one-unit response. On all 66 openings, 3, 6, 9 and 12 gave the
same first response. Yet the four local book lengths at settlement
distinguished 9 from 12 on every opening.

### Why the first reading saturates

Work through the first additional issue by a neighbour. Up to
that point the issues into 0 and the other payments into the
neighbours have the same counts in both runs. Routing is
independent of packet labels. The only possible change to
incoming counts at a neighbour is from 0.

Write g for the grant and S for the cumulative number of unused
outlets at 0 since the trigger, counting three places per visit.
The cumulative extra issues by 0 are $e=\min(g,S)$. Indeed each
visit can spend the remaining extra balance up to the number of
ordinary unused outlets. An unused balance is carried forward.
The funded issues follow the same cyclic sequence as the ordinary
issues. So at each comparison count each neighbour's occurrences
among the **next e sides** of 0 after its ordinary issues. These
are exactly the extra balances there before the neighbours pay.

If neighbour v would use c of its three outlets and has extra
balance b, it pays through the next $\min(b,3-c)$ sides beyond
those c. Stop the first time any such count is positive. Compare
only ordinary words with one identifiable block per exchange.
The laboratory checks alignment separately in the native run.

* When $g\ge3$, the set of neighbours with positive extra balance
  depends only on S and the current ordinary side. Either all
  grants can fill S places, or the next three already reach every
  neighbour. Thus the first index and set of issuers agree.
* When $g\ge9$, even the counts at that first index agree. Either
  S is at most nine or every neighbour already has three extra
  units, enough to fill every unused place.

These bounds also allow a run with no additional issue on the
window. The observed equality of the complete response from three
upward is stronger than the first implication on these samples.

## 2b · A second reading from outside

[Plan](OUTSIDE_PLAN.md) · [Reports](outside.json.gz) ·
[Reader and acquisition](outside.py)

Use the same 66 openings. Give the readers no comparison copy.
For each of two regions take all workers strictly within r working
contacts of 0, with r equal to two or five. Let the observers at
exactly r report. The groups are disjoint. Check that the interior
has no collector contact. The controlled grant can reach 0 and a
working station at distance three. The readers receive no grants.

Let V count the interior workers. Each begins with four units and
ends with one. If O payments leave the interior, I enter it and G
units were admitted inside, conservation gives

$$
 G=O-I-3V .
$$

Each exterior observer counts its receipts from the interior for
O. For I it can use its total credits C and first issued side.
It makes C + 3 issues by settlement. Every complete turn pays each
side once. Count the remaining sides from the first paid one.
The actual issues on inward contacts are withheld for checking.
This test needs a known opening, known boundary and clearance.
Unknown funding of a reporter would invalidate the C + 3 rule.

Both readings recovered the central amount on all 462 trials
with 0, 1, 2, 3, 6, 9 or 12 funded units. In 132 controls, move
three or all six units of a total of six to the lowest address at
distance three. The inner reading falls to three or zero, the outer
stays six. All 15,840 inferred inward counts agreed with the issues
recorded by the reporters.

On bounded Level 202 seed 7490 the inner group consists of 8, 10,
12, 14, 16 and 18. The outer group has twenty members. They enclose
4 and 35 workers respectively. The control station is 9.

| Added at 0 | Added at 9 | O and I at distance two | Reading | O and I at distance five | Reading |
| ---: | ---: | --- | ---: | --- | ---: |
| 1 | 0 | 3,828 and 3,815 | 1 | 17,019 and 16,913 | 1 |
| 2 | 0 | 3,829 and 3,815 | 2 | 17,021 and 16,914 | 2 |
| 3 | 3 | 3,838 and 3,823 | 3 | 17,059 and 16,948 | 6 |
| 0 | 6 | 3,835 and 3,823 | 0 | 17,062 and 16,951 | 6 |

The early detector tests an intervention on copies. The exterior
groups read a funded total from their own reports alone. This
second number does not distinguish one preparation of two units
from two preparations of one inside the same region. It does not
resolve which excitation should be assigned a rest energy.

## Replay

Run `python -IBS burst.py` and `python -IBS outside.py` with
Python 3.11 or later. Run each with `-IB` in place of `-IBS`
and add `--native` for complete settlement in both traversal
orders. Native replay requires NumPy and a C compiler.
