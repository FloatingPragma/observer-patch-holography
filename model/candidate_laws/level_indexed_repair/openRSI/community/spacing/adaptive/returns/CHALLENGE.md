# When a later question changes which issue 0 reads

**2a · A paired control after inspection.** Observer 0 counts receipts from 7. At any selected receipt it can report the door number of its own last issue, starting at zero. At D the U outlet reports the mask on receipt one of its corresponding detector copy. Can changing a question at B change both answers while the source payments stay the same?

Use positive L and the published conversion. In one comparison take UUUU throughout. In the other let **only B on trial two take straight V**. Feed the sign product from that trial to the same waiting rule. This is a control with a different question. The calculation of eight independent Z products keeps UUUU throughout.

### One comparison on both placements

Take the [delayed rule](README.md) and start at receipt 800. The next readings are 2,033 and 3,409 in both comparisons. The first sign that can change the earliest variable wait is the second. The third sign matters too. The first sign enters the choice of a fifth reading at the earliest.

| Source | B on trial two | First three products | Fourth receipt at 0 | Last issue door at 0 | D's U mask |
|---|---|---|---:|---:|---:|
| Level 2 | U | 000 | 4,748 | 0 | 7 |
| Level 2 | V | 010 | 4,648 | 2 | 3 |
| Bounded 202 | U | 001 | 4,648 | 1 | 3 |
| Bounded 202 | V | 011 | 4,649 | 0 | 7 |

Here 1 means positive. On these four comparisons **0 used door zero exactly when D reports mask 7**. At width five, B reads 32670733 or 32670820 and D reads 32671745. The door bit at 0 is already in its own journal at the selected receipt. Both priorities and both opening deposits give the same table.

For the earlier short waits, start at 818. The next reading is 819. B's change switches the two products from 00 to 01 on both sources. The third reading moves from 1,426 to 960. On Level 2 the door moves from 1 to 2 and D's mask from 3 to 7. On bounded 202 the door moves from 0 to 1 and D's mask from 7 to 3. The comparison here is door one with mask 3.

The examples were selected by search. Under this particular change on trial two, 800 and 818 are the earliest starts from 513 on which **both** the last door and D's mask change at the first possible trial on all four tapes. The individual door-to-mask correspondences above are local to these examples. For the 1,760,000 deposit the counts over all 524,288 paired starts are as follows.

| Rule | Source | Changed selected mark | Changed door | Changed D | Both reports changed |
|---|---|---:|---:|---:|---:|
| Earlier | Level 2 | 262,144 | 48,941 | 242,688 | 45,284 |
| Earlier | Bounded 202 | 262,144 | 49,888 | 242,688 | 46,236 |
| Delayed | Level 2 | 262,144 | 228,225 | 58,080 | 53,398 |
| Delayed | Bounded 202 | 262,144 | 229,330 | 58,080 | 53,448 |

### What would establish live feedback?

A replay that ignores B's late choice selects the same trial in both copies, giving zero in all four count columns. The table tests a laboratory that chooses the subsequent reading using the new answer. The source book itself is identical in the two comparisons, including 0's entire prefix through any *fixed* receipt. The detector and source were run separately. There is no event in those books by which 0 could learn B's choice or its outcome. Even an exact match to the table admits a laboratory that knew the choice and calculated the answer from the source word.

For a live challenge, withhold the decision at B from the waiting controller. Require an authenticated report of the comparison sign registered at 0 before the earlier competing reading. Record its local receipt number and check that the controller used it. In the delayed example the earliest competing date is 4,648. To separate prediction from use of an actual detector answer even when settings are disclosed, reverse B's U writing order privately on the second copy, keeping the announced setting. This additional control changes the supplied preparation. The paid local table predicts a single sign flip. No such link or private intervention was measured here.

### Detecting selection with one outlet

With UUUU unchanged on the earlier rule, the eight cells of the first three signs of any *one* outlet agree with the corresponding cells at fixed offsets 0,1,608. A alone repeats its first sign on the third trial 361,472 times against the fresh prediction 262,144. Distinguishing a fixed schedule takes one more reading on a single outlet. B shows mask 7 on the fourth trial 258,560 times with the earlier rule, 270,336 with the delayed rule and 262,144 under any deterministic fixed offset independent of the starting phase. The latter follows because translation permutes the counter residues and B is balanced. The same prediction holds for any phase-independent mixture of offsets. This detects phase-dependent selection. It does not establish a physical feedback channel.

Run `python3 -IBS challenge.py`. The reader checks the original and longer archives, the paid response table and the waits through the comparisons above. It uses the original causal prefix reader. The short archive is read only to mark 4,800 after checking the whole source tapes. The longer archive covers every counted start and its actual continuation through the latest fourth delayed reading.
