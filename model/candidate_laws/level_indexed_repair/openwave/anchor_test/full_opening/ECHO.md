# Two equal purchases and a longer echo

**2a and 2b · OW-02/03 timing control.** The same bid buys [W's two receipts](README.md). Even observer 22, who relays both probe payments at W, has exactly the same local book in both trials. Other payers can show that the second echo at 22 includes six extra round trips in one trial.

## The measurement

On the whole Level 0 opening 5007, fund 25 and clear. Bid one grant at 21 or 32 and clear. Release the same probe at 18. The job at W (35) costs one grant after 25. Both buyers win it. At credits 55 and 56 W hears 28 and 22. Observer 22 receives from 35, 13 and 21 at credits 78, 79 and 80, paying 13, 21 and 35 in turn.

| Echo at 22 | Bid at 21 | Bid at 32 |
|---|---|---|
| 78 → 79 | 22 → 13 → 2 → 13 → 22 | Same |
| 79 → 80 | 22 → 21 → 22 | 22 → 21 → 6 → 3 → 6 → 9 → 4 → 9 → 24 → 9 → 6 → 21 → 32 → 21 → 22 |

There is one surplus at a time. Follow each signed issue to its reciprocal receipt. A single comparison at 21 distinguishes the routes. After receiving from 22 does 21 next pay 22 or 6? It pays 22 in the first trial and 6 in the second. The [reader](echo.py) takes the paths directly from the signed books on both priorities. This comparison was found retrospectively.

## Which clocks and flight rules can coexist?

Try a fixed positive duration per directed hop in common units, including any fixed per-hop handling. The first echo has the same duration in both trials. In the second, every directed hop of the short echo occurs in the long one, plus both directions on each of six contacts. Thus the ratio of second to first must **strictly increase**. With equal hop costs it goes from 1/2 to 7/2.

Any clock assigning positive intervals from 22's local signed book alone, even up to a different overall scale per trial, gives **equal ratios**. Such a clock and that fixed hop model cannot both describe these comparisons. The contradiction uses no synchronization across observers.

Allow handling to depend on the turn. For example, in arbitrary units charge one per hop, add ten units when 2 immediately returns to 13 after hearing 13, and twelve when 21 immediately returns to 22 after hearing 22. This one rule gives **14 for all four gaps**. It was chosen to exhibit an ambiguity. It predicts no independently measured duration. More generally, equal gaps in common units require an excess wait on the short path exactly equal to the extra transit cost.

The next useful datum is an independent bound on the extra hold on that short turnaround or a second clock dating these two gaps without reading the same book. A bid at 22 also buys W's job but changes 22's earlier word, so the equal-book argument applies only to the other two bids. See the related [clock comparison](../../clock_crossing/README.md).

Run `python3 -IBS echo.py` here. It first verifies the entire [purchase archive](books.json.gz) and [receipt](RECEIPT.json).
