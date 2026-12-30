# How many emitter marks fall between the reflector’s two replies?

C recorded **exactly 300** of its own motor receipts strictly between issuing its first reply to E and issuing its second. The complete signed books allow **299, 300 or 301** of E's marks between those same two C events. This holds for a source occupied before the clocks started, a source occupied after E's second mark, the vacant source, and the equal-grant sham. Each clock may change its rate arbitrarily. This comparison counts events and gives no duration in seconds. [Two-echo records and apparatus](../README.md)

| Source at C | Number of E marks that could precede C's first issue | Number that could precede its second | E marks strictly between |
|---|---|---|---|
| Occupied, early or late | 3 or 4 | 303 or 304 | 299–301 |
| Vacant or sham | 9 or 10 | 309 or 310 | 299–301 |

On vacant C, E’s later coupon after mark 9 was received before C could issue the reply. That issue in turn preceded E's receipt, which came before mark 11. The second episode gives the same brackets 300 marks later. On occupied C the first coupon sufficed. E can count exactly 300 between **its own two reply receipts**. That local comparison has different endpoints from C's two reply issues; the tickets constrain when a remote issue can occur within E's book.

The [reader](read.py) pairs every issue and receipt by payer, physical door, ordinal and payload. It builds the partial order from the paired tickets and the order of every station's journal. For each C endpoint it finds the latest E mark that must precede it and the earliest that must follow. Within these limits, putting the two C endpoints into any two ordered gaps of E's mark sequence respects every induced relation on those marks and endpoints. Such an ordering extends to the entire finite partial order. The reader additionally constructs complete topological orderings for all three active counts and checks every original edge. Both collar widths reproduce the result.

**With the requests withheld**, C issued no replies. Take C's motor marks 4 and 304 on the occupied copy, or 10 and 310 on the vacant and sham copies. Each pair spans 300 C-clock increments, with 299 C marks strictly between these *mark* endpoints. Every E count from **0 through 313** is compatible. The same independently funded clocks run in this control. The source-switch and final simulator snapshots set the preparation and acquisition boundaries. Treating their capture as extra simultaneous readings of the two observers would impose an additional timing premise. The addressed exchanges supply the cross-observer ordering used here. Run `python -IBS read.py` here against the [original archive](../paired.json.gz).

For the intermediate marks, [21 exchanges date the intervening readings](transfer/README.md). Keeping both clocks running through a [reversible source switch](crossover/README.md) gives a separate test of the returned pulse spacing.
