# Two unchanged clocks can exchange which interval is longer

**Observer 10's first payer decides which of two intervals encloses the other on all 26 new qualifying releases.** The full payment records at the two clocks cannot decide this even together. The measured outcome is a comparison of event order.

This is level-indexed repair v0.1, bounded Level 202, seed 2026. The final law remains open. [Plan](PLAN.md) · [Frozen routes](predictions.json.gz) · [Settled books](flights.json.gz) · [Order reader](read.py)

With a [separate instrument](local/README.md), each observer reads the order of the four events from its own marked receipts on all 43 releases with both intervals complete.

## 2a · What the two observers receive

Use the [free-release preparation](../README.md). Let observer 3 spend a pulse of 96 grants. After settlement, on separate copies, release one grant at 8 or 9. Both launches give the following complete local books after the common preparation.

| Observer | First receipt and payment | Second receipt and payment | Third receipt and payment |
| --- | --- | --- | --- |
| 3 | From 10 to 0 | From 0 to 8 | From 8 to 10 |
| 23 | From 38 to 40 | From 40 to 10 | From 10 to 38 |

Each entry in the table gives the incoming payer followed by the next outgoing payee. Neither observer receives the launch grant directly. Compare their intervals from the first to the third receipt. Count the initial transfer of the release as one. The grant remains alone above the resident reserve, so its ordered transfers can also be followed from the matched payments.

| Launch | Receipts at 3 | Receipts at 23 | Outer interval | First payer at 10 |
| --- | --- | --- | --- | --- |
| 8 | 23, 107, 109 | 19, 21, 111 | 23 | 23 |
| 9 | 112, 114, 142 | 134, 136, 138 | 3 | 25 |

The transfer ordinals only locate the events. Subtracting them does not give a physical duration.

## 2b · A limit on local calibration

Any common dating strictly increasing on local entries and from issue to receipt puts both endpoints of 3's interval strictly inside 23's on the first release. On the second release the strict containment reverses. Thus a rule assigning the two durations in common units from the two individual books must fail on at least one release. This includes arbitrary memory of those books, separate station rates, new origins and a common positive rescaling per trial. A change of origin cancels in each difference. A common rescaling preserves their order.

If each of the transfers takes at least t in a common unit, the first difference exceeds 6t and the reverse difference exceeds 26t. The four intervening segments contain 4 and 2, then 22 and 4 transfers, with positive local handling. The order result needs no such lower bound.

Local proper durations could still be identical across the two trials if their conversion to the common dates changes. Extra delivered information, other instruments or a shared reconstruction remain possible. It gives no proper duration of the moving grant.

### The shared report and an independent check

Keep the two complete words as the enrollment criterion. If 10 first hears 23, predict that 23 encloses 3. If 10 first hears 25, predict that 3 encloses 23. One bit suffices on this menu. Without any outside report the two inputs remain identical and the answers differ.

An independent reader keeps only the order at each home and joins each issue to its matching receipt by directed ordinal. It tests reachability of the four endpoints without assigning dates, consulting the launcher or following the forecast route. The reader tries all sixteen subsets of the four additional observers.

* On the four releases with 23 outside, the additional book at 10 alone proves both endpoint comparisons. The order runs from 23 through 10 to 3 and back through 10 to 23.
* On the 24 releases with 3 outside, the unique smallest additional panel among those tested is 8, 21 and 38. The order runs from 3 through that chain to 23 and back. The proof here needs no book at 10.

The one-bit forecast and the records needed to prove an order are different questions. Swapping the two meanings of the bit misses every qualifying release.

### Transfer and replay

Before fresh acquisition, the [forecast](predict.py) used the earlier bid and source records to identify 151 filled sites on the surveyed roster of 235 and predict every route. The four earlier launches at 1, 2, 8 and 9 contributed two qualifying cases. We then replayed all 151 sites under both service enumerations. All 10,432 transfers matched. Among the 147 new launches, 26 qualified. The outside interval was 23's on three and 3's on 23. The other 121 enter the path check only. No timing conclusion is drawn for those releases.

Run `python -IBS predict.py`, `python -IBS read.py` and, with native dependencies, `python -IB acquire.py`. The [native acquisition](acquire.py) takes only the list of launchers from the forecasts. It checks the source books and roster before running the probe. Flight archive SHA-256 `8213f5522d93ffb0f5c0c1afc7c88948f7a67018869bc89238bf3de3c108ea57`.
