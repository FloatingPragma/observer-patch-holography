# Observer 4 can pay for its reply with the question itself

On the four matched placements of bounded Level 202 opening 1501, observers 4, 15 and 30 already have five of the six possible directed question-and-return paths during the union survey. The missing comparison starts at 15, reaches 4 and returns to 15. We continued each survey with its books and balances intact. Three additional units at 15 suffice. Observer 4 receives one of those units and spends it on the return through its next door. [Prior causal audit](../radar_returns/README.md) · [Preparation and controls](PLAN.md)

| Bilateral ticket | Sender's entry and own credit | Recipient's entry and own credit |
|---|---|---|
| Question from 15 to 4, door 1, ordinal 621 | 15 writes entry 3720 at credit 1857 | 4 writes entry 3805 at credit 1901 |
| Reply from 4 to 15, door 1, ordinal 635 | 4 writes entry 3806 at credit 1901 | 15 writes entry 3721 at credit 1858 |

**2a · The measured reply.** Both selected homes start with one retained unit. The apparatus grants three to 15 and enables its three payments. The first goes to 30, the second to 28 and the third to 4. Other recipients hold their receipts. Observer 4 can make one ordinary payment as soon as it has this surplus. Its two adjacent journal entries identify receipt before reply, even though both entries have the same credit. The round trip occupies one of 15’s own credits. The new units end at 30, 28 and 15. This is the minimum grant at 15 for this protocol since the first two outgoing doors reach the other two recipients. The apparatus supplies the grant and the service window. All five payload bits are already set on these tickets. Ticket ordinals, order and the two controls identify the payment that enabled the response. [Native books for all twelve continuations](books.json) · [Independent readings](readings.json)

**2b · What the three observers can agree on.** Each answered continuation admits all six ordered comparisons in its combined survey and follow-up records. This is an existence check for a causally possible return through each respondent using successive local entries and matched tickets. Here we mounted and timed the specific new 15–4 exchange. With 4 held through readout, 4 still records the same question and retains the unit. With two units granted to 15, 4 receives nothing and cannot pay. Both control windows retain the original five possible comparisons. The mounted echo’s two tickets, four local dates and duration are exactly the same on placements 0, 9, 1 and 8. Its timing contrast for the registered four-arm exchange is zero. Each credit counts a local receipt. Deducing transverse lengths or an area for the 15–30 face would require independent identification of the endpoints and calibration of range on the same preparations. [Comparison of proposed area readings](../ROUTED_VOLUME.md)

From this directory, replay both steps. The acquisition uses NumPy and a C compiler. The reader uses the standard library.

```sh
python3 -I -B acquire_return.py
python3 -I -S -B read_return.py
```
