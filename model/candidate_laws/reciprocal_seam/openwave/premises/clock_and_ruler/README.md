# Do observers hold a clock and a ruler on the same events?

The premise "One observer's clock and ruler on the same events" of the [row programme](../../ROW_PROGRAM.md#ten-open-premises-behind-the-rows) asks for an observer that times and ranges the same identified events, with a ruler that passes a geometric test ([register](../../../../../../docs/registers/OBSERVABLES.json) entries PR-160 and PR-52, gravity gate G1). Rows 20, 21, 26, 27, 28, 29 and 30 wait on it. The premise feeds the flagship's [causal precursor](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex) (`thm:source-causal-precursor`: an authenticated order of events with heights, placed in a carrier with one time and three space directions) and the clock comparison of [`Time.ClockComparison`](../../../../../../Lean/Time/ClockComparison.lean). With a clock and a ruler on the same events, observers hold the readings that every statement about ranges, speeds and delays consumes. The other rulers on record use first returns and first arrivals, and each misses a flat test.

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

## The declared field as a clock and a ruler

Under the [declared construction](../../../SPEC.md#declared-construction) light is the wave of the declared field on the face chart of the enrolled component, with one field step per comparison round (c3) and one tick per committed record (c6). It is the identified signal that the journal rulers lack. [Sphere field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_field)

- *One speed.* Away from the twelve pentagons a fully enrolled chart is a triangular lattice of face spacing `Δ`. The long-wave eigenvalue of its Laplacian is `(3/2)Δ²k²`, the step turns a mode of eigenvalue `λ` by `φ = 2 arcsin(h√λ/2)`, and long waves travel `c·tick = h√(3/2)Δ` to leading order, the same in every direction. At `h = 1/3` an owner's triangle has area `3√3/2 (c·tick)²`; speed and area scale as `h` and `1/h²`.
- *Signed pulses.* In 48 paired tests, seeds 2026120113 to 2026120128 at Levels 1, 3 and 4, observer 0 adds one unit to its first nonbridge seam `s`. The receiving seam `j` is the first nonbridge seam with disjoint endpoints that shares a face with `s`, and its two owners record `−h²(C A_F⁻¹ Cᵀ)_js` and its opposite, kick on minus kick off, on the zero background and with `j` loaded by one unit. At registered Level 4 a kick at (0,1024) changes owner 1's reading towards owner 3 by −1/9 and the reverse by +1/9, in units of e/3 ([E20](https://ldc.floatingpragma.ai/evidence.html#E20)).
- *Static clocks.* Under the stationary step a pulse delayed by k updates arrives k updates later at every receiver, and the schedule c3 turns updates into records.
- *Curvature.* The surface is closed. Twelve vertices carry a deficit of π/3 each, 4π in all, and a geodesic triangle that avoids them has an angle excess equal to the deficits it encloses. On the regular limit the optical metric of the agreed history is the static 2+1 product `−c²dt² + g_Σ` with conical vertex worldlines; the journals give a separate chronology, and the round comparison metric is a reference geometry only.

The field ruler measures the two directions of the surface that the journal rulers measure ([field directions](../field_directions/README.md)). Its tick is declared: one field step per comparison round is a premise that no clock comparison measures, the speed scales as `h`, and every count in ticks divides by the number of field steps per committed record.

## Scope

The premise holds in part. From the journals, on complete spheres of levels 6 to 8 and on one large face of the screen, every observer holds a clock, its own count of versions, and two ranges to every station on the same records, each the same from both ends, and a chart with two directions predicts the ranges to the precision of the table. On the declared construction the field adds one identified signal with one analytic speed in every direction of a regular patch, timed on the declared tick clocks, and named receivers read its signed pulse response. The two directions describe the surface that stores the records; a third direction is no reading of either.

Open are three things. The law fixes no duration for a version, and the tick is declared, so no ruler has a measured unit of time (PR-160). No clock travels between stations. No range is read in a description with three directions. The journal readers identify no signal: a first receipt is a journal delivery with a front of one gateway per version, and read chains have no front.

The remaining link is the experiment that reads range and bearing with this light, with a stable angle estimator, on the complete sphere, together with a clock comparison that measures the declared schedule, so that each station's tick is a calibrated clock.

## Rows

| Row | What this result changes | Deciding record |
| --- | --- | --- |
| 20 | Two journal ranges that the same observers hold exist for the potential to be read against, on the surface that stores the records. | The potential difference of two terminals against a range in a description with three directions. |
| 21 | A journal delivery crosses one gateway per version, and its front has six sides in the chain chart. The declared field has one analytic speed in every direction of a regular patch on the declared tick clocks. | A clock comparison that measures the declared schedule; an identified signal on the calibrated clocks and ranges of named moving observers. |
| 26, 27 | An observer's range exists for the rim of a region. By the affine probe theorem a calibrated probe of the declared field gives the same response on every background with the same source history, so no optical reading responds to a preparation of loads or pairs on this law. | The rim area of a region at matched volume, read independently of the completion count, on a law whose optical readings respond to stress. |
| 28 | An owner's triangle has the analytic area `3√3/2 (c·tick)²` at `h = 1/3`, which scales with the declared step and schedule. | The horizon identification of the calibrated screen area: the round trip of a signal to a reflector at a known areal radius, which needs a third direction. |
| 29, 30 | A count of versions and two ranges on the same records exist, and the declared field carries one analytic speed in every direction on the declared tick clocks, with its signed pulse response read at named receivers. | A clock comparison that measures the declared schedule, then the arrival of one identified disturbance on the receivers' calibrated clocks. |

## Reproduce

From a checkout of the collider, with Node.js 22 or newer:

```sh
node tools/rulers.mjs --level 6 --versions 200 --reach 25 --stations 48 --apart 6
node tools/rulers.mjs --level 7
node tools/rulers.mjs --level 8 --versions 1000 --reach 90 --stations 90 --apart 14
node tools/verify-rulers.mjs
```

`--complete` enrolls every gateway and `--corner` centres the stations on a corner. The corner controls with every gateway use 40 stations, and the Level 8 controls 70. The eleven result files beside this page hold the output of the eleven runs of the table without the run time. Each names the release, the seed and the SHA-256 of the native kernel.
