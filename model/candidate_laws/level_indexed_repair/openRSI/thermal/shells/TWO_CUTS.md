# Two readers and one bit recover a hidden purchase

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Give 3 an unknown integer X from 0 through 1040, and give 10 the rest of 1040. Clear. Repeat once with the same X and no reset. **8 and 23 can recover X, the net fraction at 3 and both endpoint counts** without reading either donor or either endpoint. They must keep one joint bit in addition to their final totals.

[Registered forecasts](TWO_CUTS_PLAN.md) · [Records](two_cuts.json.gz) · [Exact reader](two_cuts.py) · [Complete-turn comparison](CYCLES.md)

## What to read

Use command, shift and route zero, thresholds 113 and 118, after first clearance. At each of two supplied cuts count payments since the start. Observer 8 counts those received from 3, giving a. Observer 23 counts those from 10, giving b. Each can keep the parity of its first count. When comparing records, retain just whether their **sum was odd**. With the two final counts this identifies X in every case.

| X | First a, b | Final a, b | First sum | Net / paid at 3 after two |
|---:|---:|---:|---|---:|
| 10 | 195, 480 | 392, 960 | odd | 20/1175 |
| 11 | 196, 480 | 392, 960 | even | 22/1176 |

In both cases 19 receives 195 payments and 40 receives 430. The single bit from the first cut distinguishes the two expenditures, even when the two final totals and both endpoint counts agree.

## Predictions and control

For each proposed X the [reader](two_cuts.py) computes the totals **before loading the records**. Start with the registered next doors and zero surplus. At each worker distribute the current surplus in triples, then the remainder along the next doors. Repeat until no surplus remains. To see why this works, compare any two legal clearings. Neither can first exceed the other's final issue count at any station. Until that issue the station has received at most what the other clearing supplied and must keep its last unit. Thus all counts and next doors agree, including at each later cut. This calculation predicts totals only. The signed order still requires the service rule.

Across the two priorities and both worker traversals all [twenty forecasts](TWO_CUTS_PLAN.md) held. The following comparisons use these same trials.

* After one purchase there are 531 distinct pairs. Keeping both pairs after two identifies all 1,041 splits. If only the final pair is available, four purchases are necessary and sufficient on this menu. For the final count a alone the minimum is five.
* **Additional finding.** After two, the final pair alone identifies 921 singletons and leaves 60 pairs unresolved. Each tie is between consecutive X values. In 30 ties the earlier a rises by one with b unchanged. In the other 30, b falls by one with a unchanged. Thus the parity test is exact. Flipping that bit on the lower member of any tie selects the wrong fraction. Neither observer's first count alone works for all ties. The one bit is a joint statistic when they compare records. The cost of sending a report is a separate question.
* The retained information predicts the measured fraction of expenditure at 3 over two purchases, net debit divided by issues, and the separate receipt totals at 19 and 40 for every split. These use the same transfers. The two-purchase fraction can differ from the predicted [complete-turn fraction](CYCLES.md). The first five purchases at the overlapping settings also reproduce the previous acquisition.

**Scope.** The funding menu, repetition and clearance boundaries are supplied. This result does not date either boundary on a physical clock. It leaves the [single-purchase ambiguity](HIDDEN.md) intact. Inferring the preparation makes a gravitational comparison possible on matched copies. It supplies no energy scale, free release, optical delay or deflection.

Run `python3 -IBS two_cuts.py`. For all 10,410 purchases across priorities the archive holds the two link counts, issues and receipts at 3, endpoint counts and a digest of that purchase's eight books and two mark histories. The registered twelve settings also retain those books and marks. The replay checks the totals throughout and verifies the saved books. Run `python -B acquire_fronts.py --two_cuts` in the project environment for the [native comparison](acquire_fronts.py) including every digest. A second acquisition reproduced the archive byte for byte after decompression.
