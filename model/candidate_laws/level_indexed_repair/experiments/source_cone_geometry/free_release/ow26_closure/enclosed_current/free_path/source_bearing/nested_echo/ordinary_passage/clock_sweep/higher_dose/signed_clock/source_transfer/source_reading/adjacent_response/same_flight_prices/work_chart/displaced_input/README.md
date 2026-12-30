# Moving a fixed budget between contacts changes what observer 5 records

At 18 and 35, the neighbour that first brought a receipt during the source-97 purchase also gave the largest measured directional response in a three-contact comparison. Steering a later fixed budget toward that neighbour increased observer 5's receipt count in all six comparisons. This uses the actual numbered contacts and local clocks. It measures the effect of relocating funding, with no assigned angles or conversion of clock ticks to distance. [Registered comparison](https://github.com/FloatingPragma/observer-patch-holography/commit/e7495fca8d) · [Signed source and flight records](books.json.gz)

| Local observer | Contact first reporting the source | Budget | New credits at 5, away → toward | First exit of a free grant at the observer, away → toward |
|---|---:|---:|---:|---:|
| 18 | 7 | 6 | 3 → 5 | 35 → 7 |
| 18 | 7 | 12 | 5 → 8 | 7 → 7 |
| 18 | 7 | 24 | 15 → 17 | 7 → 9 |
| 35 | 18 | 6 | 0 → 3 | 56 → 56 |
| 35 | 18 | 12 | 4 → 5 | 56 → 56 |
| 35 | 18 | 24 | 11 → 14 | 56 → 56 |

**What was moved?** Each local observer has three numbered neighbours. Around the equal allocation, add two units at the selected neighbour and remove one at each other neighbour, or reverse those changes. The centre and total funding stay fixed. Testing each neighbour in turn gave the predecessor the largest increase in 5's clock in five cases and a tie in the sixth. At 35 with 24 units, favouring 52 also added three receipts at 5; favouring 56 added zero. On that same predecessor contrast, both comparator clocks at 12 and 25 also gained three. The positive sign by itself cannot identify the distant payer.

**Why the bearing survives a reference change.** In the earlier source-versus-centre purchases, each neighbour counts its receipts under the two settings and subtracts. To pick a direction, take twice one neighbour's difference minus the other two. The predecessor uniquely maximizes this score in all six cases. Sources 12 and 25 share the same maximum contact. The new uniform-contact purchase gives exactly the same score as the earlier centre reference: paying the centre adds precisely N/3 signed issues to each neighbour compared with funding them equally. This common shift cancels in the directional score. Both reference purchases also gave identical complete journals on both later free probes at every budget.

**What happened to a released probe?** At budget six the grant at 18 actually went to 35 under the away bias and to 7 under the toward bias. At 35 both biases gave the same first exit in every case even though the later routes differed. The archived opening work ruler ranks 7 nearer and 35 farther from 5 than 18. Extending that ruler through the changed preparations, or treating the budget shift as a calibrated translation of observer 18 or 35, would be additional premises. The sign of the sub-room proper-range change in the [two glued charts](../GLUED.md) therefore remains open.

All 48 simultaneous purchase books and 96 independent free-flight books matched their forecasts under both native service enumerations. Run `python3 -IBS read.py` for the measurements and `python -IB acquire.py` with the native engine dependencies for full reacquisition.
