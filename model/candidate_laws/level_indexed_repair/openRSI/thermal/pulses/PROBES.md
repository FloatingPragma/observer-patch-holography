# Four launches and a silent purchase

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** A purchase can leave no entry at 21. On a later test 21 can find its amount without seeing the buyer's record. The [fixed lookup](SINGLE.md) worked independently at 21 and 38 on **64 of 64** native comparisons. These are deterministic readings of the specified model.

[Native records](probes.json.gz) · [Acquisition](acquire_probes.py) · [Independent reader](probes.py) · [Opening inputs](PREREG.json)

## What was fixed before the run

Use the earlier opening, both commands $c=0,1$, both intake priorities and both worker traversals. Keep the original opening checks in the input file. The following program and predictions were fixed after deriving the lookup and before this follow-up. The earlier input file belongs to a different experiment on these launches.

1. Clear each purchase singly. Buy $53-c$ units at 3 and $8+c$ at 10. Add j further units at 10, with $j=0,\ldots,14$. Predict exactly the same earlier signed book at 21. Append the [1,000-unit test](SINGLE.md). Predict 15 different payer prefixes at 21 and the two amounts separately from either meter. The two counts during the test should be constant at each meter.
2. On fresh copies use $j=0$ and 14 and append 11 purchases at 3 instead. Compare the first two payers at 21 and the latest mark delivered from 40 at the first receipt. Predict payers 8 then 8 for zero and 8 then 38 for fourteen.
3. After the common preparation enclose 14 purchases at 10 between two copies of the fixed test. Supply neither command nor earlier book to the decoder.

Each receiver uses receipt order on its own clock. The laboratory knows the designated outer cuts, delivers the fixed test and clears after each admission. The long decoder gets one contiguous payer tape only, plus the initial command in step 1. It sees no dates, previous purchases, boundaries inside the tape or marks from 40. Recording parts separately lets the verifier compare the controls and the full eight signed books.

## What the observers could tell

* On each launch 21 had one earlier book for all 15 choices. Its 197-receipt test prefixes separated all 15. Counts during the test were always 72 from 38 and 162 from 8. At 38 the corresponding numbers were 78 from 21 and 138 from 23. The two independent estimates returned $(53-c,8+c+j)$ in all 60 cases.
* In the eight control runs 21 had 16 earlier receipts. At receipt 17 it heard from 8 and still knew the same mark from 40 as at receipt 16, seven above 40's launch credit. Even that whole sequence of delivered marks agreed through receipt 17 within a launch. At receipt 18 the predicted payers distinguished the two purchases. This is a two-case test only.
* The four enclosed intervals gave $(0,14)$ at either meter. The leading test restores the payment response. It advances the local clocks and writes records, so this is a prepared interval.

The traversals gave identical books and control marks. Replaying the cyclic payments gives all **72 sets of eight books**. The control marks are separate native readings. These measurements close the admission comparison on this domain. The known test costs 1,000 additional units per use. Exclude it from the estimated amount. If using this apparatus in a gravity experiment, account for its energy and when it acts. The [light and release test](../shells/OPTICS.md) uses a distinct preparation with its own purchase reports from 8 and 23. There is no physical energy conversion in this calibration.

Run **python3 -IBS probes.py** for the archived replay. Run **python3 -IB acquire_probes.py** in the model environment to compare a new native run to the archive.
