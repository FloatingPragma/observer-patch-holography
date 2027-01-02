# A blind operator controls a distant observer’s signed payment reading

**2a · OW-03/30 · Opening 1744.** Observer 0 pays two units on its second or third new receipt. Observer 31 can tell for certain whether two other observers picked matching appointments in the first case. In the second, **31's entire signed record is identical for all four inputs**. At fixed setting, even 0's full signed record reveals neither appointment. Each source's signed page identifies only its own choice. Both the work and the later free flight stay fixed.

[Protocol before acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/9e3a2d35c337d57f7287304de35d4154caf07dbf/model/candidate_laws/level_indexed_repair/openwave/anchor_test/full_opening/exits/switch/BLIND_PLAN.md) · [Native records](blind.json.gz) · [Acquire](acquire.py) · [Verify](blind.py) · [Earlier failure and calibration](README.md)

**Which instrument?** We read signed transfers and the observer's own grants. [Carried clock marks](FRONTS.md) can leak extra information if sampled. An observer with that additional input can beat the payment-only result.

[The additional reading at 9](RELAY.md) uses the clock reports themselves to compare the appointments while all 42 signed entries at 9 stay identical.

## What 31 reads

Use the [same priced pair](../TWO.md) and the order that broke the earlier prediction. Pay 37 then 34 once each, clearing each payment. At sites 32 through 37 give three units each, holding back one at 34 and one at 37. Each releases its last unit on a preselected new receipt. At 34 early means receipt 2 and late means 4. Its first intake has two receipts. At 37 early means 1 and late means 4. The operator at 0 adds two units on receipt 2 or 3. No trigger overshoots. These are choices on three local clocks. The operations can overlap. This experiment does not require the operator to act after the two sources have completed their choices.

Observer 31 counts each issue or receipt as a posting. Under ordinary priority the first fifteen are identical across the entire table.

| 34 | 37 | Posting 16 at 31 if 0 acts on 2 | Posting 16 if 0 acts on 3 |
|---|---|---|---|
| Early | Early | Pay 36 | Receive from 36 |
| Early | Late | Receive from 36 | Receive from 36 |
| Late | Early | Receive from 36 | Receive from 36 |
| Late | Late | Pay 36 | Receive from 36 |

At ordinary priority, even the complete list of twelve incoming payers at 31 before first clearance is identical. What changes is whether 31 pays 36 before or after hearing from 36. Reversing intake priority changes which payer is heard first within an intake. The first difference then appears at posting **15**. Reading just the sign at 16 still works under either priority.

## Which probabilities stay fixed?

Compare two laboratory ensembles. In one, choose early–early or late–late equally. In the other, choose early–late or late–early equally. For equal prior odds the best success from 31's page changes from **1/2 to 1**. The weighting of the trials is supplied.

* At each of 34 and 37 the complete signed page and local grants identify only its own choice and are unchanged when 0 changes setting. Each source therefore sees the same two equiprobable records in either ensemble.
* The remote witnesses 7 and 26 identify the first and second choices respectively at either fixed setting. Neither alone distinguishes the ensembles. Pooling their reports identifies both choices.
* The operator at 0 has the same full page and grants for all four inputs at a fixed setting. With 0 acting on 3, even pooling 0 and 31 supplies no information about agreement. With 0 acting on 2, the page at 31 reveals agreement and leaves both individual choices ambiguous.

Here a page includes the local signed transfers through the end of that trial, including the closing payments. Hold the opening, earlier trials, priority and available information fixed. Later disclosure of other notebooks would change the question.

## Why it repeats

After clearance pay four at 0 and five at 1 together. Clear and release one at 1 alone. It makes 19 working transfers, ending with 27 paying 36. Then 36 pays collection. Every round costs **30 grants and 762 issues** including collection, with 479 issues before the two closing payments. The final single launch and all worker totals agree across settings. Every worker has made a whole number of turns. The last payer, 36, gives the same next service lane as 34 in the original preparation.

The verification checks both possible priorities. On each, all eight inputs return to one working balance at every site, the original next doors and masks, and the same next lane. Under this protocol, new grants depend only on the new local entries. The original histories stay recorded. Since earlier entries and absolute counter values cannot affect these choices or the next transfers, induction now covers **any finite sequence** of the eight inputs within the capacity of the books. The laboratory supplies the starts and waits for clearance. The lane is used to prove recurrence and assigns no elapsed time.

The routing search chose this instrument on 1744. The native test covered all 64 ordered pairs under both priorities on continuous copies. All **256 rounds** matched their reference pages and trigger cuts. Reversing traversal reproduced the records. On each of the 128 copies the later free probe from 26 had the original signed pages at all 38 workers. These are deterministic verification cases. No prevalence among openings is inferred.

## What remains for a quantum clock?

An operator with no access to the answer can enable a second reading at another observer while preserving both source distributions. This is a comparison of relative timing during a joint preparation. No assumption that both choices were already implemented when 0 acted is needed. The two side reports are jointly readable, so an ordinary pair of classical bits can account for this table. The [dimension bound](README.md#what-changes-in-0s-notebook) applies to the pooled decoder. The experiment supplies no Born weights, coherent superposition or free oscillation at a frequency fixed by the [work price](../TWO.md).

Run `python3 -IBS blind.py` here. Run `python3 -IB acquire.py` with the native dependencies to reproduce all three archives.
