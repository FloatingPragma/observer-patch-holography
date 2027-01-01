# What does observer 0 lose by separating two readings?

**2a · Ten units distinguish two fair mixtures with certainty.** The complete signed payment words have the same distribution. So do the complete lists of marks received from observer 5. Compare one mark with a later direction on the **same trial** and the two mixtures give opposite answers. The probabilities of choosing the inputs are supplied.

[Observer reports](reports.json.gz) · [Mixture tests](mixtures.json.gz) · [Exact decoder](weights.py) · [Native replay](census.py) · [Ten fixed preparations](PANEL.md)

## One joint measurement

Use [opening A](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/local/late/pair/README.md#what-0-can-do) at bounded Level 202 with seed 1478. After clearance give one unit at each of the two remote sites in a row, in one admission. A repeated site receives two. Let the preparation clear. All rows leave the same 87,706 entries and prior report at 0. Choose the row before choosing the question. Give 0 the entire local budget at once. Start every experiment from a separately prepared copy. Neither clearance nor the duration of the wait serves as a reading.

Observer 0 counts both issues and receipts as entries. At each receipt it also learns the latest receipt number of 5 that has reached it through payments, as recorded by the [service](../../../service.c). Call this number the mark. The two indices below count from the local grant. The mark itself uses 5's lifetime count.

| Mixture | Remote pair, each with probability 1/2 in its mixture | Mark at receipt 3 | Entry 22 |
|---|---|---:|---|
| I | 10,48 | 17270 | receive |
| I | 23,29 | 17271 | pay |
| II | 10,29 | 17271 | receive |
| II | 23,27 | 17270 | pay |

Predict I when **the mark is 17270 and entry 22 is a receipt, or the mark is 17271 and entry 22 is a payment**. Otherwise predict II. The table holds unchanged for every single grant of 10 through 26. At ten the four reports have 24 entries and the same counts on each channel. At one through nine the two mixtures agree even on the distribution of the complete local report. Thus ten is minimal among these positive single grants. Split grants and other instruments could change it.

The separate distributions of the whole signed word and of the whole mark list agree at ten. They also agree for every other grant through 26 except 20 and 25. For the two-bit comparison alone, if the first row of I has weight $a$ and the first row of II has weight $b$, matching the mark and direction marginals requires $a=1-b$ and $a=b$. Thus fair mixing is essential to hiding the difference in the marginals.

## Exactly which information must be kept?

Test all 231 unordered multisets of two sites among the 21 working sites other than 0. Of these, 169 preserve the earlier report. Keep the 164 with the same channel counts on the four-unit question as (19,19). Freeze this panel. Each of the four questions below gives identical channel counts across the panel without further filtering.

A **word** records the ordered payments and receipts with the peer at each step. A **direction** keeps only pay or receive. A **full report** here includes the grant, word, marks, local service endings and the supplied local register readings after each writing step. All comparisons use one fixed priority. Both priorities give the same partition of the preparations by their four full reports.

| One grant | Pay to 3,5,7 | Receive from 3,5,7 | Direction sequences | Full reports |
|---:|---|---|---:|---:|
| 4 | 3,3,2 | 2,1,1 | 5 | 10 |
| 17 | 10,10,9 | 5,4,3 | 10 | 22 |
| 21 | 12,12,12 | 6,5,4 | 19 | 38 |
| 26 | 15,15,14 | 7,6,5 | 33 | 49 |

For each preparation take the list of its four answers. The lists have 43 distinct values for directions, 49 for words and **58 for full reports**. Only 26 of the 58 classes identify a unique remote pair.

For mixtures, each trial draws a preparation afresh with the same weights, independently of the question. There is no pairing of the draws across settings. The observer keeps the whole word and can also keep marks at specified receipt positions chosen before the trial. Count a position separately for each grant size. A mark and word from one trial stay together.

| Grant | Receipt whose mark to keep | One sufficient bit |
|---:|---:|---|
| 17 | 8 | Does the mark equal 17277? |
| 21 | 15 | Does the mark equal 17283? |
| 26 | 3 | Does the mark equal 17271? |

* **Fixed preparation.** The second and third bits together with the three words separate all 58 classes. Even with all four words, a single full mark distinguishes at most 54 classes.
* **Unknown mixture.** All three bits suffice to recover every class weight from the three joint outcome distributions. This predicts the four-unit report distribution without using any four-unit measurement of the mixture. For a fixed preparation the 26-unit word and its third full mark already determine which four-unit report occurs.
* **Lower bound.** No two fixed mark positions suffice for arbitrary mixtures. This relies on unlinked trials. On copies linked by preparation identity a list distinguishing fixed classes would suffice.

### How to reconstruct the weights

Each joint outcome frequency sums the weights of all classes that give that answer. When just one unknown remains, subtract the known terms. Applying all such deductions simultaneously recovers **42, 11, 2, 2 and 1** classes in successive rounds under either priority. The [decoder](weights.py) constructs integer coefficients for the weights and tests each formula on all 58 unit vectors. Linearity proves the result for arbitrary mixing. To check compatibility, test nonnegativity and normalization, then substitute back into every measured distribution.

If the error on each distribution is at most $\delta$ in total variation, each recovered weight changes by at most $4\delta$. Each question contributes at most $\delta$ times the range of its coefficients, including zeros. The greatest sum of those ranges over questions is four. This bound is conditional on the frequency errors.

### Why two positions fail

Of 1,176 pairs among 49 candidate positions only eight under ordinary priority and nine under reversed priority separate all 58 classes. For each of these the replay finds two disjoint pairs of classes with identical unordered answer pairs at every setting. For example, with the two last positions above, mix (29,50) and (31,71) equally. This gives the same distributions as an equal mixture of (50,75) and (29,75), even keeping the full mark values. The extra bit on the 17-unit question resolves the ambiguity. This minimum is for fixed marks added to words. Permitting local register snapshots together with the words already gives full rank.

### Second control

For the 43 direction lists the matrix of outcome probabilities has rank 38 over the rationals. Equal mixtures of (19,29)/(88,88) and (19,75)/(48,75) agree even on all four word distributions. With 26 units the third mark equals 17271 exactly on a receipt at entry 58 in the first mixture, and exactly on a payment there in the second. With 21 units the mark at receipt 15 equals 17282 on half the first mixture and none of the second. Over all single grants through 26, the first full-report difference occurs at 15 with varying channel totals. With fixed channel totals across the four inputs, 21 is the first difference and 26 the first perfect distinction.

## What follows for a quantum description

Suppose all preparation information available to the detector enters through one quantum system. Use a fixed apparatus per question, with any other memory independent of the preparation at the start. Any two different full lists differ on some setting. The effect for one certain answer there acts as the identity on one input support and as zero on the other, by positivity of the effect and its complement. The supports are orthogonal. Taking one representative per list forces **dimension at least 58** for the four full-report questions. A classical register of 58 labels with deterministic readout also suffices.

At exactly 58 dimensions the representatives occupy an orthonormal basis. Each effect deterministic on the labels is diagonal in that basis. Adding phases to amplitudes cannot alter any of these probabilities at fixed basis weights. To test a relative phase in this dimension a new effect must give a probability strictly between zero and one on at least two basis inputs, since every zero or one forces the corresponding off-diagonal entries to vanish. This is necessary only. The [OpenRSI question about overlapping descriptions](https://openrsi.foundation/openrsi-physics/commons/p/PC-000392/) assumes a continuum of ray preparations and all bases. This finite test does not establish those assumptions or derive the Born rule.

## Replay

Run `python3 -IBS weights.py` for the archives and finite proofs, then `python3 -IB census.py` with the reference dependencies and a C compiler for the native records. The latter checks the 22-site opening, uses a separate ledger for grant suffixes and compares incremental and batch service. It replays both traversals and both receipt priorities. The initial lane inherited by the remote preparation ledger only checks service order. The input pairs and settings were selected in analysis of this bounded setup.
