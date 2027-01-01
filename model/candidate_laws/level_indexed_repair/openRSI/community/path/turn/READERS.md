# Which earlier readings fix the next individual reply?

**2a and 2b · [One-unit experiment](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/SINGLE.md) · [Adaptive replay](adaptive.py) · [Independent local marks](marker.py)**

On the 64 recorded releases, H can reconstruct both individual streams of replies from **three binary readings on each branch**. The third question depends on the first two answers. Four fixed readings per branch would be needed to recover each word separately. P can see only their sums in the comparison below. P needs **five** questions to identify the ordered phase when the starts match across a payment, **seven** if each start can move independently.

There is a separate way to match a prediction without knowing a shared ordinal. One earlier payment to D from its outer station and D's local door order fix the position in the repeating word. H can find that position independently. In **1,536 of 4,096** comparisons the observers matched the readings at different occurrences of the cycle. A shared phase leaves the identity of the event unresolved.

## What can be asked?

Keep the two placements, two orientations, default intake priority and eight initial phase leads of [the acquisition](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/single.py). P is 0 and H is 33 or 3. A grant near C first advances its word by one. The next grant advances C by another one or D by three, according to its destination. The laboratory supplies the destination and marks which block the observers may sample. H counts purchases by triples of its own issues. P counts direct arrivals from H. C and D count their own receipts from H.

In the stable part of a block each branch returns a rotation of `10100100`. Write $a,b$ for the positions of C and D at the chosen start. Rotate left to advance. The unknown lead is $d=a-b\bmod 8$. The same convention works on the other orientation since its word is a rotation. The trial starts at any purchase 16 through 23 of the block. All 64 ordered pairs occur.

H may ask for the sign of one arm at a chosen offset. Count replies in four consecutive purchases and subtract one. P may ask for the sum of the two signs. This is $r_{j+4}-r_j-6$ from H's dates delivered at the two ends of the window. The cost here counts reported answers. It excludes the underlying book, absolute dates and access to extra windows.

The question of whether a later choice can use earlier answers also occurs in [PC-91658](../../equatorial/EDGE.md). Here all reports are classical functions of the same books. The adaptive choices select which entries to read.

## H can identify the word before any payment changes it

For each branch, ask at offsets 0 and 6. If the answers agree, ask at 13. Otherwise ask at 11. All three four-purchase windows are disjoint. From successive rotations of `10100100` the triples are

```text
100   010   111   001   011   101   000   110
```

They distinguish all positions. Two binary answers distinguish at most four. No three fixed offsets work. If all eight triples occurred, every two questions would agree half the time. That requires separation two or six modulo eight by the [agreement counts](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/SINGLE.md). Three positions cannot be pairwise so separated. The maximum is six distinct triples. Four consecutive residues suffice, sampled for example at 0, 9, 18, 27.

H may choose the third start separately on each arm. Once the two positions are known, advance by $(1,3)$ or $(2,0)$ for the two grants together. The replay checks **32,768 individual answers** at H and independently on the corresponding issue books at C and D, starting 128 purchases after each chosen start. This counts 64 runs, eight possible starts, two branches and 32 replies. Overlapping comparisons are checks of a deterministic prediction.

This also changes the [memory comparison](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/SIZE.md). Admit H's full adaptive report on a uniformly sampled common start, with the eight possible initial leads as preparations. The report determines the lead with certainty before any extra grant. A quantum description passing all preparation information through a density matrix to one common measurement therefore needs **at least eight dimensions**, even without identifying equal mixtures. The eight supports are mutually orthogonal by perfect discrimination. Eight suffice by retaining the lead as a classical label and drawing a common uniform rotation at readout. The same label suffices for later choices of shift at a known displacement. The smaller dimensions for one pooled agreement frequency concern a different experiment.

## P needs to know whether the start moved

Number the first four residues 0 through 3. Four more would only complement the signs, so no other single window adds a new question. With one unshifted block P can recover the distance $\min(d,8-d)$ but exchanging the arms preserves every sum.

| Requested answer from P | Fixed questions | Adaptive questions |
|---|---:|---:|
| Distance in one block | 4 | 4 |
| Ordered lead before and after the unit near C, starts matched | 6 | 5 |
| Same lead, independently chosen starts in the two blocks | 7 | 7 |

Here the requested ordered answer is the **initial** lead. The next lead is one greater. For the five-question rule ask for the four sums before the payment. They give 33 distinct vectors. Only `1111` fails to identify the unordered pair of positions, and every such pair has lead four. Equal positions give zero. Otherwise predict the sums after moving C for each possible ordering. Choose the first residue where they differ, always one of 0, 1, 2. One answer there decides. The replay checks this policy on all 512 matched starts.

For a fixed list take all four residues before, then 0 and 2 after when matched, or 0, 1 and 2 after when independent. In each block the questions can be separated by adding multiples of eight. Independent starts refer to an unknown relative displacement, not timing noise during a block.

**Exact lower bounds.** A possible case consists of the two initial positions and, when allowed, an unknown displacement added to both positions at the next start. Construct the sums before and after, retaining all leads that agree with the answers so far. For fixed lists the [replay](adaptive.py) tests every smaller subset. For an adaptive procedure stop when only one lead remains. Otherwise partition the remaining cases by a legal next question. The best worst depth is one plus the minimum over questions of the largest child depth. Discard questions constant on the remaining cases and forbid returning to the first block after entering the second. Every informative question reduces the case count. This proves the recursion by induction. In a block, visit residue $k$ on the $i$th query at offset $8i+k$ with $i$ starting at zero. These windows are disjoint and fit in the measured stretch. The replay also checks the decisions on all 4,096 independent pairs of starts.

## One earlier event at D

Here use a different comparison, after the first grant and before the second. Withhold D's previous **outgoing** payments. D selects any eight consecutive purchases starting at 80 through 87 and records only whether the outer station paid it between successive H receipts. The numbers locate the tested range in the archive. The reader receives no absolute index. In the default intake order, H pays first in that intake. The outer payment occurs exactly once. The near station pays three times outward per eight purchases and the outer station replies on one door of three.

The same [two-station calculation](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/COUNTS.md) gives the following words starting at that payment. They differ by the local door choice.

| Outer door relative to H | D's return word | Offset to the second reply in `101` |
|---|---|---:|
| Next cyclic door | 10010010 | 0 |
| Preceding cyclic door | 10100100 | 2 |

D adds that offset modulo eight inside the chosen window. H independently chooses a window and marks the unique D reply ending `101`, using the two preceding groups if needed. Relative to **either** mark the old word is `10010010`. Starting 64 purchases from the local mark, repeat that word for 32 answers, shifted by three if the second grant went outside D and unchanged if it went near C. The [check](marker.py) compares with actual D issues and H receipts for every pair of starts. It tests the wrong door as a control. Every observed eight-bit incoming strip and second destination occurs with both door choices. Without the door, that restricted record leaves two predictions.

D can therefore predict this response without either C or P. This uses one of D's own earlier receipts, withheld in the [other prediction](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/SINGLE.md#predict-ds-individual-replies-from-p-and-c). Event-by-event matching still requires identifying a transfer or equivalent evidence that fixes the cycle number. No elapsed time or autonomous phase has been inferred.

Run `python3 -IBS adaptive.py` and `python3 -IBS marker.py` here. Both are new readings of the [existing archive](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/one_unit.json.gz).
