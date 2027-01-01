# Four entries at 170 predict the lengths of two payment paths

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** At observer 170 read four signed entries. By its credit 32 it can predict whether the later interval will contain a chain of **24 or 26 payments**. Observer 131 finds the same maximum in its corresponding interval. Both counts are statements about signed records. Converting a count to proper time still requires a physical premise.

[Two paths and three stops](paths.py) · [Clock made from contacts at 106](../pendulum/README.md) · [Controls](check.py) · [Four-entry minimum and memory test](MEMORY.md) · [Native acquisition](acquire.py)

**How many books exhibit the paths?** [Eleven observers](ELEVEN.md) suffice across 3,018 matched purchases. New grants at 96 and 168 reveal a third ratio. A [positive local counter](WINDOW.md) and a [signed outside count](OUTSIDE.md) agree on the original 2,904 and fail together on 21 new matched trials.

## Which readings can they compare?

Use the [purchase after 18’s receipt 57](../PULSES.md#three-payments-before-the-return) on openings A, B and C. At 170 count receipts from 135, called $B$. At 131 count receipts from 170, called $A$. Pair the three payments $B_2\to A_1$, $B_3\to A_2$, $B_8\to A_6$. On the 192 trials below each B pulse is the last receipt of its intake and the next signed entry at 170 pays 131. Each A pulse is its matched receipt and closes its intake. Adjacency fixes no handling time.

At 170 number all signed entries from one at the purchase. Answer **24** if either of these comparisons holds, **26** otherwise.

* Entry 16 receives from 135 and entry 20 pays 215.
* Entry 29 receives from 215 and entry 31 receives from 135.

Entry 31 is 170’s lifetime receipt 32, before $B_8$. [Four positions are necessary among fixed selections through 31](MEMORY.md). On the original menu the second comparison alone works. It also predicts the count on an outside contact. [A one-bit memory test](../pendulum/LOCAL.md) shows why an additive rule using the running operation totals and previous operation can miss that count.

## What the path length measures

Match signed entries by sender, receiver and ordinal. Allow steps to the next entry on one book and from an issue to its matched receipt. Count one per matched payment and zero per step on one book. For each interval **start at its own first receipt**, follow only paths reaching the final receipt and take the largest count. No dates or delays are inputs.

At the start write zero. For any other entry take the maximum of the value at the previous entry and, for a receipt, one plus the value at its corresponding issue. Omit unreachable predecessors. This computes the maximum by induction because these are all possible final steps. The [replay](paths.py) starts one count at the first pulse and another at the middle pulse. It separately computes the maximum across the full interval. In general the two subinterval maxima give only a lower bound on that full maximum.

On the [2,712 earlier purchases](../pendulum/README.md) and all 192 new trials the two observers each get the following answers.

| Between the observer's own stops | First to middle | Middle to last | First to last |
|---|---:|---:|---:|
| Shorter class | 6 | 24 | 30 |
| Longer class | 6 | 26 | 32 |

Thus a longest path passing through the middle exists here. The equality is specific to the tested intervals. Only 170’s decision uses four entries. Verifying a path uses other observers' signed books, which the replay joins after disclosure. A forwarded path-length counter would be an additional instrument.

## A second comparison using the marks actually delivered

At the three A pulses 131 reads the latest credit from 106. Ask 106 to count every signed exchange with 77, in either direction, through its last entry at each named credit. Also have 170 record the latest credit of 77 at the three B pulses. Independently count the two directions by **receipts** in the causal past of each pulse. These checks use [the external pair selected on 48 earlier books](../pendulum/README.md#which-changes-matter).

On the ordinary new purchases the delivered marks at 131 are $(27,31,45)$ in the shorter class and $(27,31,46)$ in the longer. The triple at 170 is $(53,59,78)$ exactly in the shorter class. The corresponding counts from 106’s own book are $(3,6,18)$ and $(3,6,19)$. Their increments are half the path lengths. The causal receipt counts on the two observers’ separate histories agree with 106’s local totals, including on the controls where the path comparison fails.

Each trial uses three passive registrations, $(106,131)$, $(170,131)$ and $(170,77)$. [The acquisition](acquire.py) checks that the signed books agree across registrations and both traversal orders, and that both traversals give the same marks. Comparing the reports uses separate replays of the same preparation. No observer is assumed to receive all three streams at once.

## Changing one grant

On each opening choose three of 27, 44, 50, 71. Give those buyers and one of the following fixed groups one extra unit each, keeping the original transfer from 46 to 14.

| Extra buyers | Fixed groups |
|---|---|
| Eight | 0-5-12-14-25 or 0-14-29-31-46 |
| Nine | 0-5-12-14-25-29 or 0-14-25-29-31-46 |

For each of 24 purchases per menu use ordinary priority, reversed receiving priority at 106, one additional unit at 77, or one additional unit at 106. Make the last two changes separately at the purchase. The [eight-buyer archive](records.json.gz) tested the earlier contact and path prediction. We selected the extra comparison at entries 16 and 20 after seeing those controls, then froze the four-entry test for the [nine-buyer archive](nine.json.gz).

| Preparation | Trials | Paths of 24 / 26 | Advances in 106’s signed contacts with 77 | Wrong path forecasts using only entries 29 and 31 |
|---|---:|---:|---|---:|
| Ordinary | 48 | 12 / 36 | 3 then 12 or 13 | 0 |
| Reverse 106 priority | 48 | 12 / 36 | 3 then 12 or 13 | 0 |
| Add one at 77 | 48 | 48 / 0 | 2 then 12 or 13 | 22 |
| Add one at 106 | 48 | 48 / 0 | 3 then 9, 10 or 12 | 0 |

On ordinary and reversed trials, 44-50-71 together selects the shorter class. Reversing receiving priority changes 106's signed book on all 48 comparisons. It preserves the reported triples and the path lengths. The new four-entry rule passed all 24 nine-buyer purchases and their 72 controls. The old rule missed 10 of the eight-buyer controls and 12 of the nine-buyer controls.

## The outside reading can change with the same local history

Use opening A. The [replay](check.py) compares both complete signed prefixes through $B_8$ and $A_6$ and every mutual mark of 170 and 131 on those prefixes after the purchase. They agree across all three rows. The observers can tell the preparations apart on the outside registrations.

| Extra buyers | Additional unit | Credits from 106 at 131 | Credits from 77 at 170 | Contact totals |
|---|---:|---|---|---|
| 0-14-27-29-31-44-46-50 | 77 | 28, 30, 45 | 53, 59, 79 | 4, 6, 18 |
| 0-14-27-29-31-44-46-50 | 106 | 29, 32, 45 | 54, 60, 78 | 5, 8, 18 |
| 0-14-27-29-31-44-46-71 | 106 | 29, 32, 44 | 54, 59, 77 | 5, 8, 17 |

No function of just the two retained prefixes and their mutual marks recovers these contact totals. Even allowing any one strictly increasing conversion $g$ of the total, plus new units and origins per purchase, it cannot recover the path ratio 4 across the last two rows. Both denominators would be $g(8)-g(5)>0$. The numerators $g(18)-g(8)$ and $g(17)-g(8)$ differ. This exclusion applies to that count as an exact clock over the tested loads. Phase information, other clocks and load-dependent responses remain possible.

## Which timing statement survives?

Apply the [36-reader proof](../PULSES.md#a-common-ratio-from-a-wider-set-of-records) separately on each new trial. Assume affine conversion of local clocks and positive, repeatable delays between matched intake closes on each directed contact within that trial. The [replay](check.py) verifies a strictly ordered assignment using the signed handoff count and checks that the equations force the two intervals at both readers to be $3U$ followed by $12U$ or $13U$, where $U$ is 131's interval between credits 28 and 29. Their ratio equals the independently computed path ratio on every trial.

This agreement gives a conditional prediction for a clock at 170. With the extra unit at 77, for example, the repeated delays predict a ratio of 4. Equally spaced receipts from 135 predict 5. A constant duration per reported contact of 106 with 77 predicts 6 or $13/2$. These are different readings on the same two intervals. A separately calibrated elapsed-time measurement remains open. Converting a payment count into a unit of proper time, separating waiting from flight and inferring curvature would each require further evidence.

## Reproduction

Run `python3 -IBS paths.py` for the earlier path tests, `python3 -IBS check.py` for the new trials, `python3 -IBS memory.py` and `python3 -IBS shared.py` for the memory comparisons. The [earlier external count](../pendulum/README.md) has its own check. The native comparison `python3 -IB acquire.py` uses NumPy and the reference build tools. The optional `--record` only creates missing archives.
