# A change of shared entropy at fixed surveyed volume

Two laboratories can agree about the order of work payments on complete Level 1 and Level 2 screens. A third observer receives both answers. Changing how often the two answers agree changes their joint entropy. Across all four possible histories, **all six surveyed distances, all four boundary triangle areas and the tetrahedral work volume are identical at each purchase size**.

Start with the [independently measured one-unit source](../README.md) at D. Buyers A and B purchase equal amounts, once each per word, in order AB (0) or BA (1). Run two words in succession, with ordinary clearance after each individual purchase and no reset. At each word boundary every home has exactly the same cumulative six door counts across all four histories. The sequence in which it received its payments can differ.

| Complete screen | Work per purchase | D credits in first pulse for AB / BA | Z credits in third pulse for AB / BA | Third observer's total report receipts for 00 / 01 / 10 / 11 |
|---|---:|---:|---:|---:|
| Level 1 | 277 | 177 / 209 | 210 / 252 | Home 141 reads 126 / 230 / 200 / 305 |
| Level 2 | 117 | 87 / 56 | 200 / 107 | Home 440 reads 164 / 358 / 225 / 419 |

The budgets are the smallest integers at which **both** receivers' own certified integer count bands separate the buyers, using the previously measured door network. An observer can even cover the payload labels and the timing of the individual purchases. On Level 1, home 139 reads its ninth new journal entry and home 85 reads its 925th. On Level 2, home 276 reads entry 9 and home 266 reads entry 595. The fixed door tests came from separate acquisitions one grant larger than the test. Z calibrated the start of its word using a pooled A+B purchase. Both reporters then fund actual payments encoding only their own decoded bit. The third observer reads one total between the report opening and final clearance. The four possible totals lie in disjoint bands computed in advance. The routing and credits are ordinary repair. The choice of work amounts as a communication code is supplied. [Plan](PLAN.md) · [Clock standards](training.json.gz) · [Paid science records and reports](books.json.gz)

### What the entropy tests

Let t be the supplied probability that the two words agree. Give each matching history probability t/2 and each unequal one (1−t)/2. Either observer alone sees a fair bit. Their received pair has entropy **ln 2 − t ln t − (1−t) ln(1−t)** in nats. These are the probabilities of a specified preparation ensemble. The four settlements establish which readings the observers actually receive in each member.

Before any reporting work, buy the tetrahedron independently on every complete two-word history, using a zero column and one purchase at each of A, B, D and Z. On Level 2 the total work area and volume are **2.266995 and 0.171486** at 96 grants per buyer, and **2.264449 and 0.171105** at 192. The [reader](read.py) compares the exact squared quantities on Levels 1 and 2. Since all four histories have the same work geometry at a fixed dose, changing their weights leaves its mean area and volume constant. Reporting takes place after this survey cut.

At t = 3/4 the entropy derivative is **−ln 3**. The area derivative is zero. No constant area coefficient can cancel that slope for these readers. Moving the preparation all the way to equal independent words gains **(1/4) ln(27/16) ≈ 0.130812 nats**. At independence the first derivative vanishes, so this test distinguishes the reference preparations too. [Checked local implication](Stationarity.lean)

The [shared-record gravity implication](../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean) uses a physical entropy contrast and a proper boundary area at fixed proper volume. This experiment tests the entropy of two decoded records against the work tetrahedron on the same history. Identifying a physical boundary, stationary reference and normalized source predicting excess attraction remains open.

Run `python3 -IBS read.py` to verify the data. In the simulator environment use `python3 -IB acquire.py --training` and `python3 -IB acquire.py`. From the RER Lean project run `lake env lean /absolute/path/to/Stationarity.lean`.
