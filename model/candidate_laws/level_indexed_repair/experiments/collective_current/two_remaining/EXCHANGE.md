# Which reply did Ada receive?

**Ada keeps exactly the same journal for her whole life in four settled openings.** In one, Bea replies at once. In two, she first hears back from one of her two other neighbours. In the fourth, she hears back from both in succession. Comparing their journals distinguishes all four cases. Ada alone cannot tell even after settlement.

This is an experiment on [level-indexed repair v0.1](../../../SPEC.md). It establishes which counts observers can recover. A physical duration per exchange remains open, as does the final law. [Complete sphere](exchange.py) · [Larger comparison](conditioning.py) · [Tests](../../../test_reader_exchange.py)

## 1 · One change at either of two doors

Start with the complete Level 0 sphere, the five original source labels of placement 1 and the ordinary collector at home 19. Give each working register its resident unit. Give Bea (11) and two senders (13 and 31) one extra unit each. The initial hands in [the replay](exchange.py) keep the paths outside the comparison from paying Ada again. Leave priorities fixed. No later grant or hold occurs.

Bea starts by paying Ada (0). Her next three doors lead to 14, 18 and Ada in that order. Ada pays Bea back. Sender 13 can pay 14 before Bea does. Sender 31 can likewise pay 18. Change the initial door at each sender from 2 to 0 to divert that payment. Each arm aims its first payment at Bea, so moving its funding changes **which event precedes its payment to Bea**. The design is deliberate. No frequency in random openings follows from it.

## 2a · What reaches Ada

Ada's entire payment book in decimal bytes is `5 17 149 146`. Both receipts name Bea. Their reports of Bea's credit are 0 and 3. Ada sends first to Bea and then to 5. She seals the same pair of source labels at her second receipt. The replay compares every field of her expanded journal, including her opening, contact numbers, payloads, peer gateway and any acknowledgements. Reversing independent work produces identical settlements in each case.

## 2b · What the four observers can establish together

Match each payment by sender, door and ordinal and compare its labels. Between Bea's receipt from Ada and her reply, an arm counts as a return if Bea first pays it and then receives from it. Check the same order at the arm. These orders determine the following paths through the records.

| Hands at 13 and 31 | Returns before the reply | Path from Ada's issue to her receipt | Dispatch carrying the reply |
| --- | --- | --- | ---: |
| 2, 2 | Neither | 0 → 11 → 0 | 1 |
| 2, 0 | 18 | 0 → 11 → 18 → 11 → 0 | 2 |
| 0, 2 | 14 | 0 → 11 → 14 → 11 → 0 | 2 |
| 0, 0 | 14 then 18 | 0 → 11 → 14 → 11 → 18 → 11 → 0 | 3 |

The paths express causal order. They do not trace a material unit through a mixed holding. In the last opening Bea receives from Ada, pays 14, receives from 14, pays 18, receives from 18 and pays Ada. In the first opening she receives all three payments before issuing any of those three. Even her total credits and debits agree.

### Minimum report for a single request

Consider ordinary service with positive initial holdings. Between two successive payments from Bea, Ada pays her exactly once, in the first dispatch after the earlier receipt. A dispatch is one nonempty batch of at most three issues. The lanes alternate, so the request reaches Bea before her next dispatch. It funds at least one issue. Cyclic service reaches Ada's door within three issues. A dispatch that misses it must be short, exhausting all spare units. A new receipt must separate it from the next dispatch. Thus Bea can count the runs of issues from receipt of the request through the reply. Each such run belongs to one dispatch up to that reply.

Give Ada one additional report from Bea with no other channel, including no arrival time from a separate clock. Require exact recovery on every admitted opening. Identical Ada journals force distinct reports for distinct answers. The table attains both alternatives for immediacy, all three dispatch counts and all four sets of returning arms. The respective minimum alphabet sizes are **2, 3 and 4**. Bea can send the yes or no answer, the run count, or one flag per arm. For the arm question the flags record whether each arm has paid back after Bea paid it before this reply. These are possible reports computed from Bea's own prefix. The native journal does not deliver them to Ada. There is no lower bound here on the storage of a general repair law.

### When even both endpoints miss the difference

Keep the second row, with hands 2 and 0. Change the initial door at 18 alone from 0 to 2. Now **both complete endpoint journals** agree with the second row through settlement. Bea still replies on her second dispatch after Ada's request. The longest chain of matched payments goes from

* 0 → 11 → 18 → 11 → 0
* to 0 → 11 → 18 → 17 → 4 → 17 → 18 → 11 → 0.

For each issue, look back at the sender's earlier receipts. Among those reachable from Ada's request, extend the longest chain by one. This recursion on matched tickets proves the lengths. Using just the two endpoint journals, even after unlimited comparison, gives the same answer in these two cases. No function of Bea's journal alone could send Ada the missing path length. The dispatch result above concerns only Bea's own activity.

### A signal from the interior

A label bit that starts at a single register reaches a given payment exactly when that register belongs to the payment's causal past, counting its sender. The proof is induction. Each sender keeps its opening labels and takes the union of the labels on every earlier receipt. Labels have no effect on which doors are paid. So two replies can be distinguished by placing that bit precisely at a register that appears in only one of the two pasts.

In the first four openings the possible even-register origins of the reply are exactly 0, 14 and 18. The two switches 13 and 31 belong to the past only when they point towards the arms. Both are odd. The ordinary source placement uses even registers. Keeping the doors, collector and funding fixed, **no rearrangement of such labels distinguishes the four cases by the reply mask**. This statement concerns the union of labels. It does not cover the order in which pair pages form.

In the longer route, 4 joins the set of even origins. Move the existing bit of value 4 from register 26 to register 4. The predicted label on Ada's second receipt is 22 there and 18 in the other four. All five native replays give those readings in both traversal orders. Every station retains the same paid sides and incoming slots as before moving the label, and both readers retain their credit reports. This chosen probe makes the detour visible to Ada. It gives no duration per payment.

### A necessary calibration test

Could a clock computed only from Ada's journal give the same duration in all five cases? For a specific test, split the interval along each displayed path at the intermediate **issues**, ending at Ada's receipt. A leg includes delivery and any handling up to the selected next issue. Suppose independent instruments bound every such leg between positive \(L\) and \(H\) in the same units on Ada's scale. An identical clock reading would have to belong to all four intervals

\[
 [2L,2H],\qquad [4L,4H],\qquad [6L,6H],\qquad [8L,8H].
\]

They intersect exactly when \(H/L\ge 4\). At equality, lengths \(4L,2L,4L/3,L\) per leg on the respective paths all give \(8L\). For the two settings with identical journals at both ends, the corresponding cutoff is 2. This is sharp for those interval bounds alone. A hidden difference of elapsed time would follow if calibration instead established \(H<4L\). **No such calibration was supplied by counting the transfers.** In particular a fast intervening exchange and slow handling on the direct route remain possible. No common spacetime or proper clock has been inferred.

## 2a · A larger test with the two installed readers

Return to the [two Level 202 preparations and their controls](PREFIX.md). Install the law's existing readers at 123592 and 123599. Reindex whole homes and preserve physical doors and priority. Both absorbing exteriors settle. All earlier retained payment bytes match. We also retain each reader's `latestForeignCredit` at each receipt. At direct delivery the reported maximum equals the sender's current credit. Only that sender advances its mark, direct delivery carries its latest value and no relay can carry a later one. We check against the opposite book on every direct delivery, both ways.

The original 183 common bytes no longer describe the entire available record. The first different mark at 123592 is at credit 77, with 88 against 89. At credit 89 the values are 103 and 102. The comparison at receipt 77 distinguishes this pair retrospectively. It supplies no general prediction of the later reply.

Select exchanges by the single-request rule above. Write \(d\) for the increase between the two directly reported credits of 123599. If the reply is immediate then \(1\le d\le 3\). If it is later then \(2\le d\le 4\). Each missed dispatch needs a receipt, and together they can spend at most two issues before reaching the right door. The final intake can then have at most two more receipts since the requester sent only once. Thus four rules out an immediate reply. Three can accompany either answer, even with no change of law.

| Increase | First 24, immediate | First 24, later | Other 12, immediate | Other 12, later |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 142 | 0 | 62 | 0 |
| 3 | 494 | 6 | 250 | 11 |
| 4 | 0 | 52 | 0 | 30 |

Each column counts exchanges, with many shared histories. The 1,047 exchanges include 99 delays. The increase of four certifies 82 of them. The book comparison at the relay establishes the other 17. These counts carry no independent sampling interpretation.

## 2b · Which comparisons force the earlier timing bound?

The [earlier bound](PREFIX.md#how-much-disagreement-allows-the-same-local-clock) compares complete words at each end of a directed payment, assigning one date to an intake and its issues. It uses the full panel, including later comparisons. Change either condition below in the original seating. Exact [integer dates](conditioning.json.gz) agree at all 40 shared central marks with zero variation of delay within each resulting class.

| Change | Matched transfers in the two runs | First gap | Span from credit 63 to 90 |
| --- | --- | ---: | ---: |
| Also match the units each endpoint retains after its word | 2,583 and 2,587 | 8,192 | 117,964 |
| Use only ancestors of the 40th central intake within the 28 books | 2,001 and 1,975 | 4,096 | 58,709 |

For the first test each endpoint starts with four and updates its count from its own issues and receipts. For the second, follow prior words and incoming tickets backwards within the panel. Compare the original word classes only on that cut. The checker verifies strict local order, positive transfer times and exact class agreement on the indicated domain. These dates exhibit alternatives. They need no claim of optimality. The original incompatibility depends on which transfers are treated as repetitions and on having the later records.

## Replay

From this directory run `python -IB exchange.py` with NumPy and a C11 compiler. Run `python -IBS conditioning.py` to check the saved comparisons with the standard library. Run `python -IB prefix_run.py --readers` and repeat with `--controls` to reproduce [the first reports](stamps.json.gz) and [the other reports](stamps_controls.json.gz). The [tests](../../../test_reader_exchange.py) pin the five original settlement fingerprints and the SHA-256 digests of the three uncompressed evidence files.
