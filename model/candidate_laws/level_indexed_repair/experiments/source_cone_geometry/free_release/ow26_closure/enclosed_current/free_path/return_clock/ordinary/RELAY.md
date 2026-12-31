# Three receivers predict the delay at a fourth

**Observers 33, 35 and 79 each predicted how many extra marks observer 2 would count.** All three agreed on every one of 321 exposures. On 53 the release missed the instrument and all three predicted zero. On the other 268 the extra count ranged from one to 29. Each receiver read its own book without the purchase setting, the buyer's address or a comparison copy. Observer 2 checked the prediction against a matched release.

This is level-indexed repair v0.1 on the bounded Level 202 patch, opening 2026. A second paid clock runs at 52 and responds to a local receipt. The experiment measures a controlled delay in payment counts. Proper time remains open and the final law has not been found.

## 2a · A clock that stops on a receipt

Use the [317 preparations](INTERVALS.md) and the [registered protocol](PASSAGE.md). Start the instruments on one booking. Observer 2 counts receipts from 1. Clock 52 buys one full turn at a time, paying 33, 35 and 79 once each. The laboratory collects the extra deposits at the receivers after they record them. No collector removes an ordinary deposit. On its first new receipt 52 stops buying turns. Without a receipt it stops at 48.

Each turn advances the next three grants. On an immediate stop the collector takes back the unused three before the next issue. Omitting this refund in the first implementation failed the funding check. The replay verifies the cancelled amount and all final balances. The clock-only copies pay 48 full turns. In the delayed treatments the clock spends its advanced grants on the first additional turn.

Launch after 2 hears seven direct marks. Repeat on a fresh copy after thirteen. Only 2 sees this setting. On both trials the receiver at 33 looks for three local entries in order.

1. A receipt from 16 carrying the launch label.
2. A receipt from 52 without that label.
3. An issue to 54 carrying the label.

The label at 2 never leaves during the preparatory purchases. On 46 of the 53 negative cases **an earlier purchase** also follows 16 → 33 → 54. A test that simply finds the two edges in the merged history would misdate that passage.

## 2b · Compare three local counts

The triple occurs on all 264 positive cases and on none of the other 53. Count unlabelled payments from 52 before the triple at 33. At 35 count all payments from 52 without the launch label. When the launch moves by six marks at 2, both counts rise by six in every positive case. The return interval at 2 stays the same. In the negative cases 35 reads 48 both times.

Call the transfer numbers of first arrival at 33 and 52 on the ordinary flight i and j, starting at one. The first is odd and the second even. Each full turn of 52 supplies one receipt to each reader. At 33 the payment from 16 precedes the payment from 52 in their shared group. The first arrival at 52 stops the next turn. Consequently the counts are a + (i − 1)/2 at 33 and a + j/2 at 35. The common starting count a was six on 119 preparations and seven on 145 for the first launch. Subtraction cancels it. The [ticket check](passage.py) recovers gaps of 3, 4, 5, 6 and 7 marks on 27, 1, 48, 1 and 187 preparations respectively. The comparison uses local order and transfer counts. It assigns no duration to a service round.

### When the first reading misses the delay

With buyer 77, 33 counted 27 and 35 counted 34. Observer 2 counted 39 marks on its return. Letting 52 keep buying turns through turn 48 **left the two earlier readings unchanged** while 2 counted 53. The fourteen additional turns carried the launch label. The first reader at 35 had deliberately ignored them.

We registered a [second comparison](DELAY.md). On receiving its first payment, 52 buys one, three, seven, seventeen or twenty-nine additional turns according to a fixed rotation over the preparations. Buyer 77 gets all five settings on separate copies. An unvisited clock still stops at 48.

Count the payments from 52 with the launch label. In the free books, when the route reaches 52, both 33 and 79 get one such payment. Each subtracts one from a positive count. Observer 35 gets one precisely when 56 also sends it the launch label. It subtracts one in that case. These background corrections were chosen on the earlier flights. They need a new test on another route family.

| Extra marks predicted separately at 33, 35 and 79 | 0 | 1 | 3 | 7 | 17 | 29 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Matching exposures at 2 | 53 | 55 | 55 | 52 | 53 | 53 |

An extra funded turn consumes three doors and restores the original next door. The collectors take its three deposits. The extra grant on the route still has to wait to leave 52. Removing the paid turns from both sides of each bond recovers the complete original payment order and label bytes. The returned first-pair pages at 2 also agree. The [reader](delay.py) checks this separately from the delay prediction. Once grants mix at 52 the register does not name which individual grant paid an exit. See the [funding ambiguity](../../../../../../../outer_binding/guide_modes/opposite_attachment/last_job/phase_source/finer_clock/third_train/shared_observer/LEMMA.md).

### A conditional limit on elapsed time

For buyer 77 the counts were 39, 40, 42, 46, 53, 56 and 68 including the original control. Suppose direct marks at 2 are uniform, the baseline return has the same date relative to the seventh mark across copies, and every added turn increases that date by the same Q in direct periods. Put that mark at zero. Let x be the baseline return date. The book places the return after mark 39 + n counting from zero and before the next mark, for each tested number n of additional turns. Thus

    39 < x + n(Q − 1) < 40.

The endpoint settings n = 0 and n = 29 give **28/29 < Q < 30/29**. Every intermediate setting lies between the same endpoints, so the bound is sharp for this local comparison. This ratio describes added delay under the stated assumptions. Measuring a freely moving clock and relating its period to this instrument remain separate questions.

## 2a and 2b · Equal costs can hide a delay

The [next test](GATE.md) keeps the purchases at 52 and buys 21 more grants when 20 first receives. On 318 of 321 exposures there is such a receipt. Keep the first, fourth or eighth payment back to 9, collecting the other seven and all fourteen side payments. The change at 2 is zero, three or seven more marks. On the other three exposures, with buyers 37, 60 and 89, the release misses 20 and the laboratory spends nothing there.

Between the three choices, **every contact word outside 2 and 9 agrees**. Even the combined books of 33, 35 and 79 and their retained pages miss the difference. At 2 and 9 the totals by door and payload still agree. Order matters. At 9 count arrivals from 20 before the first payment to 2, discard the first and add the remainder to any one of the three older predictions. This resolves the total change on every exposure. Moving the purchase to 24 after the return adds zero.

Without the paid clocks or withdrawals, give 20 the same extra grants at its first receipt if it has one. On all 317 preparations the prefixes through the return at 9 and 2 agree with the original release. The first door at 20 already pays 9. Paying more neighbours leaves that issue in place. The [work comparison](PRICES.md) uses ordinary settlement throughout.

## Replay

Run `python -IBS gate.py` on the [matched records](gate.json.gz), SHA-256 `85bffd987ecf0f19259b2d7d1fcd711ab000faffc553d37732d30c5da7337b15`. Run `python -IB acquire_gate.py` to repeat both enumerations.

Run `python -IBS delay.py` here for both comparisons. Run `python -IB acquire_passage.py` and `python -IB acquire_passage.py --delays` for fresh settlements in both service enumerations.

| Archive | SHA-256 |
| --- | --- |
| [Two settings and the continued clock](passage.json.gz) | `4a23a4150c89bd9af8eead1a3f1b2e853f9cec026a7b219c40fb13760991e5d9` |
| [Extra purchases](delay.json.gz) | `4e5afd28e12ae7fb1278b5e1f06e1417b903228642e621da8a345df8ccc65ae7` |
