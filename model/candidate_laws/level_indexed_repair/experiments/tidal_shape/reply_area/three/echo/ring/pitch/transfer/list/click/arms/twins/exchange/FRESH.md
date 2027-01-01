# One reading predicts a turn and a carried count

**2a and 2b · Bounded Level 202, seed 1486.** With 19 and 40 comparing records, six people see exactly the same payments for 160 turns in two preparations. One extra payment lets 40 tell the preparations apart on its own clock. Place that payment at the other relay instead and every date at 40 agrees again. This time **the count brought from 19 changes**. The earlier clock comparison predicts both the size and direction of that change.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-readers) · [Reader](fresh.py) · [Original runs](fresh.json.gz) · [First purchases](purchases.json.gz) · [Earlier registration](registrations.json.gz) · [Later pulses](later.json.gz) · [Other positions](positions.json.gz)

## An example for 40

Start 40 first. In the order 19, 8, 21, 38, 23, 10, 3, 40 set the initial doors to **00100020** or **00100010**. Only 3 changes its first outlet. Give 19, 21, 23, 3 and 40 one unit each. The remaining three start empty. On separate copies each interior worker buys its first issue one unit at a time. In both preparations the bills in interior order are **2, 1, 2, 1, 2, 1**.

On fresh copies give 40 another 600 units and let it pay three times. Give 19 another 600. Each sponsor counts a turn every three payments it makes. A mark on 40's receipt gives the latest receipt number at 19 that 40 has learned so far. In each pulse trial, give one extra unit to the indicated relay at the end of the first intake reaching its own receipt 93.

| What is compared | First outlet 2 at 3 | First outlet 1 at 3 |
|---|---:|---:|
| No pulse, 40's turn at receipt 33 | 66 | 66 |
| Pulse at 8, 40's turn at receipt 33 | 66 | 65 |
| Pulse at 8, mark on 19's receipt 34 | 32 | 33 |
| Pulse at 23, 40's turn at receipt 34 | 67 | 67 |
| Pulse at 23, mark on that receipt | 31 | 30 |

There is an earlier comparison on copies. Register **23 and 10** together. On 23's seventh receipt it has heard of receipt **2 or 3** at 10. The larger early count goes with the earlier return and the smaller late count.

A second way to prepare the example uses doors **00100210** throughout. Put the unit at 3 or move it to 10. All five rows are unchanged. The first-issue prices now reveal the move. The earlier comparison at 23 first differs on receipt 11, with counts 3 and 4. So six people using the original instruments can agree on every reading here and still leave two explanations for their results.

## The rule

Use the arm being prepared to select the instruments in advance.

| Arm | Reader | Far relay | Near relay | Early registration |
|---|---:|---:|---:|---|
| 10 and 3 | 40 | 8 | 23 | 23 with 10 |
| 21 and 38 | 19 | 23 | 8 | 8 with 21 |

Take differences in the same preparation order throughout. Use fresh copies for each operation.

1. Register the near relay with its neighbour in the table. Compare the two lists of marks on the relay's receipts. At the first unequal entry, numbered 4 through 14 here, the difference is one in magnitude. Call its **negative** $d$.
2. Register 19 and 40. Give the **far** relay one unit at receipt 93. The difference in the sums of the reader's turn numbers at its receipts 33 and 34 equals $d$.
3. Instead give the **near** relay one unit at receipt 93. All the reader's receipt dates agree. The difference in the sums of its marks at receipts 34 and 35 equals $d$. The pair 36 and 37 works too.

The early relation was found in the data. The later tests used only the signed difference from step 2 for their predictions. The near relay's threshold moved to 141 and 144. Before running these trials we predicted equal dates and the same $d$ at receipt pairs 50–51 and 51–52 respectively. Then we predicted the result at 36–37 for thresholds 94 through 98. **All 1,330 checks passed** across 190 matched pairs in the first receipt priority. These reuse the openings. Some release thresholds can select the same intake.

## Why the delay can change

In the first priority, let the near relay use any threshold $93+6j+r$ with $0\le r<6$ and integer $j\ge0$. Read marks at **$36+2j$ and $37+2j$**. Give each sponsor $600+10j$ extra units and follow $160+4j$ turns. The date agreement and signed difference still follow whenever the counts fit the apparatus.

The reader checks the six base positions and reconstructs the transition from 24 to 28 turns of each sponsor before the pulse. The doors and interior balances repeat. Each sponsor spends ten net units. Both sponsor marks at every site rise by two, each relay receives six payments and the same side is due to pay next. Inserting one such cycle restores the original spending capacity at the cut. The extra initial funding leaves each earlier sponsor visit at three issues. The shifted threshold therefore selects the corresponding intake in the remaining history. Taking maxima commutes with adding two to both incoming and retained counts. Every subsequent sponsor receipt number increases by two and its turn by four, preserving the differences. Iteration gives the stated rule. This counts local records under a specified service order. It assigns no elapsed time to the service order.

## What was hidden

A search compared both relays' incoming and outgoing payments, their service positions and the marks from 19 and 40. Each starting order has $3^6 2^6=46{,}656$ interior preparations. An 18-turn calculation groups them into 16,298 classes. In 82 classes per order two continuing configurations survive. In each such class we selected two openings with the same six bills and one changed first outlet. In 13 per order we also found a pair with unchanged outlets and a relocated unit.

The reference simulator checked those **164 plus 26 pairs** under both receipt priorities for the first three steps. With no pulse the six outside books, the individual incoming sponsor marks before merging and the reconstructed service positions agree through 160 turns. Both sponsors' expanded journals agree by digest. Exactly the two workers on the selected arm have different signed books. In the 26 double preparations the six outside books and both sponsor reports also match between preparation methods for each corresponding outcome, across all tested pulse choices. The rule concerns specified comparisons. Changing the registration on a copy can reveal more, as in the [earlier two-stream test](blind/MARKS.md).

This establishes a second physical readout at fixed local bills. The initial outlet can be read directly by its owner. A classical payment sequence explains all the outcomes. Equal bills do not establish unchanged probabilities for quantum alternatives. No energy, proper time or Born probabilities have been inferred.

Run `python3 -IBS fresh.py` here to verify the 4,940 full trials, comparisons and recurrence from the archives. Add `--search` to repeat selection. With simulator dependencies `python3 -IB fresh.py --native` regenerates the records in both traversal orders, including 4,560 first purchases and 760 short registration trials.
