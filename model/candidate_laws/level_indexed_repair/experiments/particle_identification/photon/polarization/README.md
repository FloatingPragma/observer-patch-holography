# The held angle a calibrated Level 202 polarization table cannot reproduce

**Three native analyzers pass the axial tests for photon polarization. On the same four-donor source, every independent analyzer misses a held oblique test.** Its best average reading is **75%** correct. Ideal photon polarization gives **85.3553%**. In a two-setting experiment on heralded photon polarization, Spekkens and colleagues measured **85.1929% ± 0.0030 percentage points**. They used relative coincidence counts at orthogonal settings of a rotated optical beam displacer. The bounded Level 202 result uses equal enrollment, with a receipt on every new query. The optical number is a comparison between instruments with those respective counting conventions. [Published optical experiment](https://doi.org/10.1103/PhysRevLett.102.010401) · [Authors’ numerical result and counting method](https://research-repository.griffith.edu.au/server/api/core/bitstreams/57302d97-aa4f-59bd-9fa0-74e914cf5524/content#page=4)

## What the held test asks

On the settled bounded Level 202 stock-four bank, the source admits one unit at A, B, C or D, physically registered donors 5, 25, 27 and 128 on seed 1478. The six pole preparations enroll AB or CD, AC or BD, AD or BC, with each member of a pair equally frequent. Three separately operated analyzers give certain opposite answers on their own pair of poles and half on each crossed pole. They read actual clock marks at observer 0. Equal donor weights and the assignment of the six poles to axes are part of the instrument. [Six source preparations and original receipts](patch-books.json.gz)

Identify the first positive pole X+ provisionally with horizontal polarization at 0°, its opposite X− with 90°, Y+ with 45°, and Y− with −45°. A linear photon polarizer at 22.5° accepts the H and +45° poles with probability cos²(π/8) and their opposites with 1−cos²(π/8). At −22.5° it favors H and −45°. Equivalently name the four preparations 00 = X+, 11 = X−, 01 = Y+, 10 = Y−, and ask either of two independent detectors to guess its requested bit. These are laboratory angle assignments for a testable correspondence. No triangle bearing was assumed to measure an optical angle. [Polarization probability and calibrated optical axes](https://www.quantumlab.nat.fau.de/english/basis/index.html)

## A bound on every downstream analyzer of these poles

For any fixed query, let qA, qB, qC and qD be the positive-response probabilities for the four actual donor preparations. The response to AB is (qA+qB)/2, and likewise for each pole. This follows from the preparation itself. Each exposure draws just one donor. A chosen donor initiates the same experiment in either pole that contains it. A second independent draw would change the preparation. The prospective analyzer may retain the whole accessible history, adapt to local reports and use independent randomness. It has no separate signal indicating which pole was requested.

Let x be the positive-probability contrast X+ minus X−, y the contrast Y+ minus Y−, and z the contrast on the third axis. Direct substitution gives

    x + y = qA − qD,                x − y = qB − qC.

Their upper bound is one. Averaged over the four equally enrolled inputs, success on the first requested bit is ½ + (x+y)/4. For the second requested bit it is ½ + (x−y)/4 using that query's own contrasts. Both are at most ¾. Ideal polarizers require √2 in the corresponding sum or difference. At least one of the four pole probabilities must therefore miss the ideal by at least **(√2−1)/4 = 10.3553 percentage points**. This worst-case bound is sharp. Independently choose the earlier X or Y instrument with equal probability, reversing the Y answer for query two. Each pole's individual success is then exactly ¾. This construction uses two physically distinct old settings and an external balanced selector.

There is also an exact angular description. For an unbiased analyzer the mean of its four donor probabilities is ½. Solving for the four probabilities gives qA = (1+x+y+z)/2, qB = (1+x−y−z)/2, qC = (1−x+y−z)/2, qD = (1−x−y+z)/2. Requiring each to lie between zero and one gives **|x|+|y|+|z| ≤ 1**. Every point of this octahedron is attainable by mixing the measured axial analyzers and their reversed readouts. Its only unit-length vectors are the six calibrated axes. Rotating a sharp polarization analyzer through an intervening angle requires another source encoding to retain the sharp quantum prediction on this menu.

## Two fresh measurements with positive receipts

For query one, give station 12 one unit, clear, then supply three units together at 3. For query two give 0 one unit, clear, then three at 5. In both queries the final funded neighbor has one resident before the dose. Three extra units force it to pay each of its three doors on the next visit. Ada at 0 must receive once from that neighbor. At her first receipt she reads her own credit, the payer and the retained mark of 5. There are four native analyzer units per exposure, with no mechanical energy calibration. The cold fingerprint and complete donor preparation receipts match the preceding archive. [Frozen protocol and anchors](PLAN.md) · [All new native endpoint books](held-books.json.gz)

| Source donor | Query one, Ada credit / reported mark of 5 | Query two, Ada credit / reported mark of 5 |
| --- | --- | --- |
| A | 1913 / 1894 | 1917 / 1897 |
| B | 1912 / 1892 | 1912 / 1894 |
| C | 1912 / 1892 | 1915 / 1896 |
| D | 1912 / 1892 | 1912 / 1894 |

The first query uses the marks for A and D for calibration, and the second uses B and C. Read the nearer anchor and reserve the other donors' scores. The positive outcomes for A,B,C,D are (1,0,0,0) and (0,1,0,1), respectively. Both independent queries attain the 75% overall bound. Individual pole probabilities differ from the balanced X/Y construction above. Covering the retained mark and using the next registered scalar, Ada's own credit, also gives 75% on each query. The common source tag alone is unchanged within each query. The measured conclusion applies to this specific source of six preparations. Other light-like modes of level-indexed repair remain open. Its scope differs from the one-unit marked-circulation trial and from 72's receipt of a third station's clock phase.

Run `python3 -B readout.py` to reacquire the eight new exposures from cold settlement. Run `python3 -I -S -B score.py` to match the positive tickets, recover the original axes, apply the two held calibrations and independently enumerate all deterministic donor responses. [Scored records](comparison.json)
