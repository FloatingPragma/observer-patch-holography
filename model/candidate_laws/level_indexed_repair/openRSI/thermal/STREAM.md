# Four contributions in one continuous history

**OW-19 · 2a and 2b · bounded Level 202 opening 1486.** Observers 19 and 40 can measure the [four equal variances](CENTRAL.md) without preparing a distribution of starting reports. They keep their books through 1,092 single admissions. The four contributions in a block have population covariance $I_4/5$ over the 260 blocks. Moving one intervention five blocks earlier breaks this result with the **same work at each site and the same final doors**.

[Recorded transfers](streams.json.gz) · [Acquisition](acquire_stream.py) · [Replay](stream.py) · [Variance theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean)

## How to take the reading

Start at first clearance. Admit one unit at a time, clearing before the next. For each admission each leaf reports its issues through collecting door 0 minus those through collecting door 1. Keep blank books as zeros. Use the sum of the two reports, then check the difference as a second convention. Count local receipts and issues on the two books. The apparatus supplies the clearance cuts and grants. No elapsed time enters.

* A block consists of four separate admissions, one each at 21, 38, 10 and 3 in that order. Keep all four measurements as one row.
* After every five blocks, admit one extra unit. Number these groups from 1 through 52. The extra unit goes to **19 after groups 26 and 52**, to 40 otherwise. These 52 interventions are recorded and paid for separately. They are excluded from the four columns by design.
* Form the population covariance of the rows. Test both sign conventions. A single nonzero mean, unequal squared column total or nonzero cross product rejects the predicted moments.

The test was derived from earlier door arithmetic. The new runs continue a single history for each preparation and protocol. Each starts from one of the [four original books](acquire.py). These cover two commands under both priorities. Opposite worker traversals agree byte for byte. The repetitions check reproducibility. They provide no independent statistical sample.

## What was recorded

In every main run the column sums vanish and the matrix of column dot products is $52 I_4$ for **both** sign conventions. The controls illustrate why the four columns matter. The last two columns below give the sum over blocks of the squared four-reading total. Divide by 260 for its variance since the total has mean zero.

| Groups paying 19 | Distinct starts | Four column sums using 19 plus 40 | Total squares, plus | Total squares, minus |
|---|---:|---|---:|---:|
| 26 and 52 | 260 | 0, 0, 0, 0 | 208 | 208 |
| None | 130 | 36, 4, −4, −36 | 208 | 208 |
| 25 and 52 | 255 | 1, −1, −3, 3 | 206 | 210 |

Sending every extra unit to 40 gives the same uncentred dot products as the main run. Its covariance changes on subtracting the means. Looking at the total alone would miss this failure. In the last row, shifting the intervention leaves identical final doors. For the sum convention the variance ratio to the main run is $103/104$. For the difference it is $105/104$. The sign of the change would reverse with a relabelling at one leaf. The average of the two variances stays $4/5$.

## Why an arbitrary initial report suffices

Use the [cleared door coordinates](../phase_marks/DOORS.md) $(a,b)$ modulo $(1040,2)$. They name reports reconstructed from issues. The four admissions translate the report by $(832,0)$ in total, in any order. The five block starts in a group therefore cover exactly one class $(a\bmod 208,b)$ and the group ends at its initial doors before the intervention.

A grant to 40 adds $(72,1)$ and one to 19 adds $(32,1)$. Within the classes modulo $(208,2)$, adding $(72,1)$ has order 26. It preserves $a-8b$ modulo 16. The first 26 groups exhaust all classes with that value. The intervention at 19 changes the value by eight. The next 26 groups exhaust the other half. Thus the 260 block starts visit **exactly once** each report of a single residue $a\bmod 8$. The final intervention is included in the funding comparison and cannot influence any earlier reading.

For each of the eight residues, summing the [door correction](CENTRAL.md#why-the-coefficient-is-one-fifth) $\Phi$ over its 260 reports gives $-1300$. This finite count is checked over all acyclic last-door reports. Translation by any single donor sends one whole residue to another. Hence the correction averages to zero in the flux difference for each column. Exactly 52 of its 260 entries pay out at a leaf.

Use the [sign reversal proof](CENTRAL.md#four-separate-scalar-contributions). Toggling an eligible leaf's starting collecting door adds or subtracts its own grant translation, preserving $a\bmod 8$. It reverses its one sign and preserves the other answers. Thus every column has zero mean and all distinct columns have zero cross products. Each square counts a single hit. The proof works for **any fixed order** of the four different donors. Only the stated order was acquired here.

## Is the intervention placement forced?

For the recorded order, among the $\binom{52}{2}=1326$ placements of two grants to 19, **only 26 and 52** pass both moment tests for every cleared start. The [finite check](stream.py) computes a five-block sum and dot products for each of the 416 group classes. It follows each placement by addition until one start fails or all pass. This counts all cyclic starts within each group since cycling its five rows leaves the moments unchanged. A failure on one initial report suffices to exclude a universal guarantee. Both controls fail for every start. The particular total squares in the third row depend on the preparation. In 152 of the 416 classes even that control gives 208 for both totals.

The physical meaning remains open. Equal variance and zero covariance are now records of one procedure for the four terms in the finite variance theorem. Another source of the same work gives different statistics. The law does not select this preparation as a galaxy, assign a physical mass per grant, identify radial cuts or make a calibrated prediction for motion and light. A physical use of a signed scalar also needs an orientation convention that observers can check. The intervention schedule was chosen to test the theorem.

Run **python3 -IBS stream.py** here. To regenerate the three protocols and compare the bytes run **python3 -IB acquire_stream.py** in the reference environment.

## Small replay for review

Keep [standalone.py](standalone.py) beside [streams.json.gz](streams.json.gz). Run **python3 -IBS standalone.py** with Python 3.10 or later. This second implementation uses the standard library alone. It takes the eight workers' contacts, supplied programme and two initial door reports from the [earlier measurement](books.py). With one extra unit at clearance there is just one surplus, so the only possible issue is at its current holder. Follow it through collection, recording the issue door and reciprocal incoming slot at every step. A worker's next issue door advances modulo three. The active worker may wait for its lane. No such wait adds an entry.

This reconstructs all eight signed books byte for byte on 13,104 admissions. It then repeats the placement test directly on all 2,080 previous-door forests without using the modular coordinates. It checks the local continuations after the supplied initial reports. Regenerating those reports from the larger preparation requires the full acquisition.
