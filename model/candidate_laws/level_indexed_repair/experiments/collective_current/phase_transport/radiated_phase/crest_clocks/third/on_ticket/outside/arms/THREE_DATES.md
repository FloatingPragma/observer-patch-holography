# Three messages at observer 0 and the time between them

**All three messages are separately readable. Counting them as three physical ticks forces at least one of eleven delivery durations to change by 7/6 of a tick between the two controls.** Conversely, stable delivery durations force the three entries to tie in time on the original opening. The observations distinguish the messages. They leave the timing choice open.

[Plan](THREE.md) · [Native openings](triple_runs.py) · [Reader and sharpness check](triple.py) · [Complete-sphere comparison](REVERSALS.md)

## 2a · What the receivers learned

These are prepared runs of level-indexed repair v0.1 on the bounded Level 202 chart, with its absorbing boundary. The final law remains open. Use the [frozen chart](../../../../../../../../../data/L202-321-equal-stock-original.npz), SHA-256 `e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a`, placement 1 and seed 31000. The register numbers are local to this chart. The archive includes each observer's home and lane. Register 0 is observer 0 at home 0, lane 0.

On the union of two rings every station starts with four units. Other working registers start with one. Stations 0, 10, 12, 14 and 16 start with independently switchable bits 1, 2, 4, 8 and 16. The experiment supplies the initial doors and the receiving orders. Each comparison uses the first payment on the named directed contact. Here are the first three receipts at 0 with all labels present.

| Opening | Payers in order | Payloads in order |
| --- | --- | --- |
| Common | 3, 5, 7 | 3, 13, 17 |
| First reversal | 5, 3, 7 | 13, 3, 17 |
| Second reversal | 3, 7, 5 | 3, 17, 13 |

In all three openings 3 tells 0 about 10, 5 tells 0 about 12 and 14, and 7 tells 0 about 16. The reader checks both ends of all eleven returns. Fourteen separate bit readings per order each admit sixteen switch comparisons. All 672 preserve the recipient's earlier entries and change exactly the chosen bit on the forecast receipt. The 96 settlements agree with opposite enumeration and with the scalar service.

## 2b · An inequality that requires no handling model

Take the circuits (0, 3, 10, 25, 12, 5, 0) and (0, 5, 14, 29, 16, 7, 0). Count only the odd-to-even deliveries. Start with plus and alternate. On either circuit the alternating sum of durations is the sum of the three plus-minus receipt differences less the sum of the three plus-minus issue differences.

On the common opening all three receipt differences are nonpositive and all three issue differences nonnegative. On reversing that circuit every sign reverses. If the directed durations survive the reversal up to one positive common factor, the alternating sum must vanish on both. Each local difference must then vanish. On the common opening this ties 3 to 5 and 5 to 7 at 0. No absolute unit enters.

### Allow a change in travel time

Now require a minimum gap t between consecutive receipts at all five even stations in comparable units. On circuit one, in the first reversal, all three receipt differences are at least t. On the second reversal the order on this circuit is back to the original sign, but at 0 the two receipts from 3 and 5 now enclose 7. Their difference is at most −2t. Hence the sum changes from at least 3t to at most −4t. The issue orders can only increase the separation. Six legs share at least 7t of change. On circuit two the roles exchange. If even one receipt is always worth a positive tick, exact stability fails.

The bound is sharp **for these selected deliveries**, allowing simultaneous issues. Here are offsets in sixths of a tick.

| Opening | Receivers 0, 10, 12, 14, 16 | Senders 3, 25, 5, 29, 7 |
| --- | --- | --- |
| Common | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 |
| First reversal | 0, −2, −4, −5, −5 | −1, −3, −5, −5, −5 |
| Second reversal | 0, 0, 0, −1, −3 | 0, 0, 0, −2, −4 |

Date each selected issue at the sender offset. Date its receipt at 60 plus the receiver offset plus six times the number of earlier receipts there. All durations are positive. Each of the eleven varies by exactly seven sixths. These dates are a consistency witness. They do not measure a travel time. A delay between physical arrival and registration could produce the variation.

The [two-wave experiment](CYCLE.md) asks which interval survives when each observer can read a second message.

## Replay

Run `python -IBS triple.py` and, with native dependencies, `python -IB triple_runs.py`. The [ten observers' books and complete tape digests](triple.json.xz) have SHA-256 `68db4f3f019f60614a4fa806ae143116f55fcce644c70e71cd90b83ca11fb606` as stored.
