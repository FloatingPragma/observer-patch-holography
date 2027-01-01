# A bit at receipt 16 predicts a reading at 19

**2a and 2b · [PC-010417](https://openrsi.foundation/openrsi-physics/commons/p/PC-010417/) · bounded Level 202.** Observer 110 wants the next delivered mark of observer 75. At its own receipt 18 it has two current reports and one bit saved two receipts earlier. A rule fixed on purchases with two and three extra buyers gave the exact next reading on **1,485 of 1,485** new purchases with four extra buyers. The best possible rule using just those two current reports misses at least 64 of them.

## A comparison one can repeat

Follow the [purchase protocol](README.md) on A, B and the additional opening C. In order at buyers 5,12,25,35,27 the preparation of C uses (4,0,1,0,1). Use all subsets of the specified size from the twelve buyers. Each extra buyer receives one additional unit. Write $M_v(j)$ for the latest receipt number of observer $v$ that has reached 110 by its own lifetime receipt $j$.

1. At 110[16] keep the bit $q=[M_3(16)=113]$.
2. At 110[18] take $b=M_{29}(18)$ and $c=M_{137}(18)$.
3. Predict $M_{75}(19)$ from the table. At 110[19] read it.

| $b$ | $c$ | Prediction if $q=0$ | If $q=1$ | New trials by measured mark |
|---:|---:|---:|---:|---|
| 136 | 33 | 66 | 66 | 84 at 66 |
| 136 | 34 | 66 | 64 | 28 at 66, 36 at 64 |
| 137 | 33 | 63 | 63 | 135 at 63 |
| 137 | 34 | 66 | 63 | 324 at 66, 36 at 63 |
| 138 | 33 | 64 | 64 | 546 at 64 |
| 138 | 34 | 64 | 64 | 296 at 64 |

The two columns give the fixed rule, including branches that need not occur. Outside the table it abstains. All new trials landed in the table. **Example.** Give extra units to 0,12,14,29. Both A and B give $(137,34)$. The earlier marks are 111 on A and 113 on B. The next readings are 66 and 63 respectively.

There are two collisions. On the second row even choosing the most frequent outcome makes 28 errors. The fourth costs at least 36. The row majorities attain 64 errors, so the bound is sharp even if one chooses the rule after disclosure. Always setting the bit to zero makes 72 errors. This proves the need for at least two memory values **with these two current reports** and no other information. One bit suffices. No probability model for how the purchases arise is assumed.

## How the rule was selected

The [staged design](PLAN.md) gives each prediction and its control. The stages are recorded together in this release. They are internal tests on a deterministic model.

* **Two extra buyers, A and B.** The reports from 75 at 110[12] through [18] are $(42,42,42,m,49,49,60)$. The fourth mark is 48 exactly when 29 gets the extra unit and 45 otherwise. On the 110[18] to [19] return, the [payment paths](BRANCHES.md) have eight or ten arrows. The two counts occur 100 and 10 times at 45, and 3 and 19 times at 48. Even using that full prefix one must miss at least 13 of 132. The actual mark at [19] separates the alternatives.
* **First transfer test.** From A and B select reports at [18] from 5,19,137 to predict whether 75's next mark is 66. A second rule uses 57 in place of 19. Both transfer to 65 of the 66 C purchases. Both fail on C with 0 and 29. Even all four reports jointly give the same $(197,37,17,34)$ on B with 0 and 29, B with 0 and 50, and C with 0 and 29. Their next marks are 63, 64 and 66. Across all 198 purchases the eight-arrow cases give 63 four times and 64 another 155 times. All 39 ten-arrow cases give 66.
* **Three extra buyers.** Use 3,29,137 all at [18]. The fifteen triples from the 198 cases determine every exact training answer. The frozen table gets 651 of 660 new readings right, has no entry for six, and errs on all three openings with 0,25,29. These failures led to keeping the earlier bit.
* **Four extra buyers.** The bit rule fits all 858 earlier cases. The table above reports only its new test on 495 four-buyer subsets per opening.

## How much can 110 ask of the reports?

On the **198 two-buyer purchases**, allow one question to return one sender's latest mark at a chosen receipt from 12 to 18, with a separate symbol if no new credit arrived since the cut. The reader can recall these marks when 110 reaches 18. It gets no preparation label or other inputs.

**Two fixed questions cannot decide even whether the next mark is 66.** For each question collect the pairs of purchases needing opposite answers that give the same response. Every two such collections intersect. For an adaptive second question split the remaining pairs by their common first answer. Each group must have some question that separates every remaining pair in that group. These are necessary and sufficient tests. [The replay](next.py) checks every varying column from the payment books.

Nine first questions pass that adaptive test for the binary decision. All ask at [18]. For example, read observer 0's mark. At 183 predict yes, at 186 or 187 predict no. At 182 predict yes exactly when 137 reports 34. At 185 predict yes exactly when 211 reports 6. This example is reconstructed from the books. It needs access to the selected marks at the same receipt. Restricting both questions to odd senders excludes every such pair.

**No adaptive two questions predict the exact mark.** Use pairs with unequal numerical answers in the same test. No first question passes. The three reports above attain the minimum. Even all such reports through [17] agree on A with 29 and 50 and A with 14 and 29. Their answers differ, 63 and 66. This bound concerns the specified reports. It does not cover arbitrary summaries computed jointly by other readers.

## What the instrument checks

The native listener registers one sender opposite 110 per copy. It measures the marks separately. The copies have identical signed payment books under all tested placements and both traversals. The passive forwarding rule permits the comparisons to be combined. In particular, sorting the two clocks by a common time coordinate is unnecessary. Selecting a passive sender and supplying a bit of memory are instrument choices. Free simultaneous installation of arbitrary probes would be an additional premise.

This is a finite result about what information a reader needs to predict a later fact. [Separate memories](../parts/README.md) address the quantum prediction question with a supplied probe. The forecasts here derive no Born distribution, physical elapsed time or gravity. An independent duration comparison is still needed for the [price rule](RIGIDITY.md).

Run `python3 -IBS next.py`. [A and B books](README.md#reproduce-the-comparison) · [C books](third.json.gz) · [First probes](probes.json.gz) · [Two more senders](two.json.gz) · [Three buyers](stress.json.gz) · [Four buyers](four.json.gz). The last two files keep measured marks and one digest of the signed books, extra roster and loss per purchase. [Native replay](acquire.py) regenerates them.
