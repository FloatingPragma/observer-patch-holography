# When can W tell that N received twice in succession?

**2a and 2b · Registered N and W.** On the [14-receipt preparation](../../README.md), W can tell when the [specified batch](../BATCH.md) changes the order in N’s book. W reads only the successive N credits delivered with its own payments from N. It needs no labels on the commands, indication of their boundaries, or shared clock origin. This detects consecutive entries at N. Their physical separation in time remains open.

## Predicting the next four marks

If W detects a change at mark m, its next four incoming marks are **m, m, m+3, m+4**. The fifth is ambiguous even given the complete past. To see why, consider the WP command from offsets (2,0,2,0). Translate the N starting credit to two for illustration.

| Preparation | Marks arriving at W |
|---|---|
| Ordinary | 4, 4, 5, 7, 8, 8, **10**, 11, 11, 14, 15 |
| Batch | 4, 4, 5, 7, 8, 8, **11**, 11, 11, 14, 15 |

Both versions end at (2,0,0,2). Of the sixteen possible following commands, four begin with N and give m+5. Twelve begin with a neighbour and give m+6. These are counts of legal choices. No distribution of future grants is assumed.

## The shortest window using only differences

The [finite check](detection.py) enumerates nine possible starts and sixteen ordered commands per start. Include one additional possibility for the batched WP command. Each of these 145 transitions produces a list of marks at W. Join lists whenever the first ends at the next starting setting. N advances by 14 per command. This gives 1,757 positions where a mark can arrive. One position is the changed mark.

Pair that position with each of the 1,756 others. Take one step back on both paths, keeping all predecessor pairs with equal differences in the delivered marks. Repeat. A surviving pair witnesses two admissible histories that agree over that window. Every starting setting can be reached from the commissioned opening. After 22 steps there are 25 predecessor pairs. For example, fifteen consecutive increments of one followed by 2,0,1,2,1,0,3 are ambiguous. After 23 steps no pair survives.

Consequently **24 successive marks suffice and 23 can fail** for a decision at the changed receipt using only the differences in a fixed window. Exactly 49 sequences of 23 differences lead to it. The reader `flags` returns the one-based positions matching them, starting at position 24. Count after commissioning, excluding the commissioning grant. If W knows that opening, `opening_flags` checks the first 23 positions separately. Only position 20 can be a target there.

A control gives W the additional alignment of the 14-receipt cycle. The four consecutive marks m−4, m−3, m−3, m with m congruent to 11 modulo 14 then suffice. The last three alone recur at twelve ordinary positions in the finite table. Any change to the drive, permitted reordering or recorded mark requires a fresh check. Run `python3 -IBS detection.py` here to verify the proof.
