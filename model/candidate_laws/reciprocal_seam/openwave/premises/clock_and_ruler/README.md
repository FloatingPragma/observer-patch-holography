# Do observers hold a clock and a ruler on the same events?

The premise "One observer's clock and ruler on the same events" of the [row programme](../../ROW_PROGRAM.md#ten-open-premises-behind-the-rows) asks for an observer that times and ranges the same identified events, with a ruler that passes a geometric test ([register](../../../../../../docs/registers/OBSERVABLES.json) entries PR-160 and PR-52, gravity gate G1). Rows 20, 21, 26, 27, 28, 29 and 30 wait on it. The premise feeds the flagship's [causal precursor](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex) (`thm:source-causal-precursor`: an authenticated order of events with heights, placed in a carrier with one time and three space directions) and the clock comparison of [`Time.ClockComparison`](../../../../../../Lean/Time/ClockComparison.lean). With a clock and a ruler on the same events, observers hold the readings that every statement about ranges, speeds and delays consumes. The rulers on record before this test use first returns and first arrivals, and each misses a flat test.

## The test

**Preparation.** A complete sphere of level 6, 7 or 8 of seed 2026120113 in release `20261203-electric-seams-v1`. Only the gateway offers enter: the enrolled gateways are rebuilt from the seed, and the outcome of the primary repair plays no part. Stations are the middle observer of one of the twenty large faces of the screen and observers drawn around it, each at least a fixed number of gateways from every other. The draw rule, the chain length and the station spacing are fixed before the readings.

**Observers and readings.** Each observer counts its own records by version. Two rulers follow from the agreed order of the records under the reading that links every consultation.

- *First receipt.* Two observers each first hold the other's home record at the same version of their own journals, the number of enrolled gateways between them. The record of that receipt returns after twice that many versions where the sender's journal is that long, as it is for every pair of stations, so the range is half a round trip on one observer's own count.
- *Read chains.* A record is read into the next record of its own observer and of each enrolled neighbour. Follow a chain of reads from the home record of observer a for T versions, each reader of a record with equal weight. The weight of the chains that end in the record of b at its version T, divided by the number of readers of a record of b, is one number k(a, b) for both observers. The chain range ρ at chain length T has ρ² = −ln( k(a, b)² / (k(a, a) k(b, b)) ). ρ has no unit, belongs to its T and is a range only for chains that are long against the separation.

A chain of T versions needs journals of T versions. Every observer within S gateways of the centre has a journal of at least the last version of the centre less S, and the reader refuses a chain that this bound does not cover. It also refuses stations more than T gateways apart, which no chain of T versions joins.

**Comparison.** A ruler measures a flat surface when a chart with two directions predicts every range. Such a chart is fitted to each ruler by classical scaling, and every range is compared with the chart distance of its pair. The first-receipt range per unit of the chain ruler's chart distance is then read against the bearing of the pair in that chart. A ruler whose front is round in the chart shows no dependence on the bearing.

**Controls.** The same reading with every gateway of the screen enrolled: counting gateways on a lattice of triangles gives a six-sided front with harmonics 2/35 and 2/143, and the reader has to find them. The same reading with the stations around a corner of the screen, where five observers close a ring, the surface is a cone and no flat chart exists.

The readers are `docs/LSS/record-rulers.js` and `tools/rulers.mjs` of the [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider). Its verification `tools/verify-rulers.mjs` counts the chain weights of a small case in whole numbers, finds the same number from both ends exactly, recovers the weights from the links of the engine's own order, and checks the fit on points of a plane and of a cone. An independent recomputation reproduced every number of the table and the chain weights to fourteen digits.

## Result

| Sphere | Stations | Gateways apart | Chain versions | Flat chart misses first receipts by | Flat chart misses read chains by | Least direction of the chain chart | Sixth harmonic of the bearing | From bearings drawn at random |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Level 6 | 48 | 6 to 49 | 200 | 5.4% | 4.8% | −0.0123 | 1.2% | 1.2% |
| Level 7 | 50 | 10 to 88 | 420 | 4.3% | 3.5% | −0.0074 | 2.2% | 1.1% |
| Level 8 | 90 | 14 to 180 | 1,000 | 3.1% | 2.5% | −0.0036 | 2.5% | 0.3% |
| Level 6, every gateway | 48 | 6 to 50 | 200 | 4.2% | 0.21% | −0.0009 | 5.7% | 0.5% |
| Level 7, every gateway | 50 | 10 to 90 | 420 | 4.0% | 0.15% | −0.0006 | 5.8% | 0.4% |
| Level 8, every gateway | 70 | 14 to 180 | 1,000 | 3.9% | 0.10% | −0.0004 | 5.7% | 0.3% |
| Level 6, around a corner | 48 | 6 to 50 | 200 | 6.8% | 4.5% | −0.0299 | 0.2% | 1.4% |
| Level 7, around a corner | 50 | 10 to 84 | 420 | 5.6% | 4.5% | −0.0252 | 0.3% | 1.2% |
| Level 8, around a corner | 70 | 14 to 168 | 1,000 | 4.9% | 4.4% | −0.0411 | 0.1% | 0.5% |
| Level 6, every gateway, around a corner | 40 | 6 to 47 | 200 | 6.3% | 3.8% | −0.0392 | 0.3% | 0.7% |
| Level 7, every gateway, around a corner | 40 | 10 to 88 | 420 | 6.4% | 4.2% | −0.0431 | 0.4% | 0.8% |

With every gateway enrolled the read chains fit a flat chart to 0.10 to 0.21 percent, and first receipts cross a number of gateways per unit of chain range that follows the sixth harmonic of the bearing with an amplitude of 5.7 percent, the 2/35 of the lattice. On the registered spheres one gateway in eight is not enrolled. Both rulers then miss a chart with two directions by 2.5 to 5.4 percent on average, the chain ruler by less in every row, and single pairs of near stations miss by half their range and more. The mean misfit does not tell a corner from a large face on Levels 6 and 7. The least direction of the scaling does on every level: −0.025 to −0.041 around a corner against −0.004 to −0.012 on a face.

On the registered spheres the chain range is no distance for every pair: it exceeds a detour through a third station by more than one percent of the range for 16, 8 and 4 percent of the pairs on Levels 6, 7 and 8. First receipts never do.

The sixth harmonic of the registered Level 8 sphere is 2.5 percent against 0.3 percent from random bearings. Judged against the layout of the screen, a diagnostic of the computation, its crest lies 0.05 degrees from the bearing of the gateways, as on the control, and read chains carry none. Around a corner it is absent. The six sides are a property of the wiring that stores the records, read by counting gateways.

Both rulers are functions of the agreed order of the records, which follows from the journal rule. They are no independent measurement. The reader compiles the tables of all pairs and fits the charts. An observer holds its own row: two ranges to each station and no bearing.

## Scope

The premise holds in part, on complete spheres of levels 6 to 8 and on one large face of the screen: every observer holds a clock, its own count of versions, and two ranges to every station on the same records, each the same from both ends, and a chart with two directions predicts the ranges to the precision of the table. The two directions describe the surface that stores the records. They are no reading of the dimension of space, and a bearing of a chart is no bearing in space.

The test did not address four things. The law fixes no duration for a version, so neither ruler has a unit of time (PR-160). No clock travels between stations. No range is read in a description with three directions. The reader identifies no signal and has no calibrated clock, so it reads no limiting speed: a first receipt is a journal delivery with a front of one gateway per version, and read chains have no front.

The reading that the test does not exclude is that an identified signal has one speed in every bearing on observers' calibrated clocks. The record that decides it is the arrival of one identified signal at stations in six bearings, timed on the receivers' own calibrated clocks.

## Rows

| Row | What this result changes | Deciding record |
| --- | --- | --- |
| 20 | Two ranges that the same observers hold exist for the potential to be read against, on the surface that stores the records. | The potential difference of two terminals against a range in a description with three directions. |
| 21 | A journal delivery crosses one gateway per version, and its front has six sides in the chain chart. No limiting speed is read. | An identified signal on calibrated clocks and ranges of named moving observers. |
| 26, 27 | An observer's range exists for the rim of a region. | The rim area of a region at matched volume, read independently of the completion count. |
| 28 | Unchanged. | The horizon identification of the calibrated screen area. |
| 29, 30 | A count of versions and two ranges on the same records exist. | The arrival of one identified disturbance at stations of known range, on the receivers' own calibrated clocks. |

## Reproduce

From a checkout of the collider, with Node.js 22 or newer:

```sh
node tools/rulers.mjs --level 6 --versions 200 --reach 25 --stations 48 --apart 6
node tools/rulers.mjs --level 7
node tools/rulers.mjs --level 8 --versions 1000 --reach 90 --stations 90 --apart 14
node tools/verify-rulers.mjs
```

`--complete` enrolls every gateway and `--corner` centres the stations on a corner. The corner controls with every gateway use 40 stations, and the Level 8 controls 70. The eleven result files beside this page hold the output of the eleven runs of the table without the run time. Each names the release, the seed and the SHA-256 of the native kernel.
