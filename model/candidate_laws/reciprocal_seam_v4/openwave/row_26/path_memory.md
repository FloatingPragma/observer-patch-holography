# What five position reports add to the first one

**On this seven-holder tree the distribution at write 57 predicts every monitored position history at 57, 60, 63, 66 and 69.** Two preparations give identical probabilities for every such history. Omit the measurement at 60 and their return probabilities split. The clock counts and repair rule stay the same.

[Calculation](path_memory.py) · [Probabilities](path_memory.json) · [Direct evolution](test_path_memory.py) · [Interval checks](test_path_precision.py) · [Volumes and observer names](path_volume.md)

## 2a · A comparison at one home

Use [the same visitor and six neutral holders](path_volume.md). Home X is 1370899760. At each chosen stop all seven holders record where the visitor is. X compares its two yes reports at 57 and 63 on repeated fresh copies. Count the 60th continuing write in both experiments. Either record the intermediate position and pool all its outcomes, or leave it unmeasured. No earlier trits are taken on these copies.

| Probability | Plus | Minus |
|---|---:|---:|
| At X at 57 | .228069 | .228069 |
| At X at 63 given X at 57, intermediate position recorded | .312504 | .312504 |
| Same return, intermediate position unmeasured | .197440 | .192871 |
| Both X reports, intermediate position unmeasured | .045030 | .043988 |

The last row uses every trial. A total absolute error below .00052 per joint rate resolves the split. If the initial position distributions differ by at most ε in total variation, every event on the fully monitored histories differs by at most ε under this fixed transition rule. These are predictions of simulated follow-ups. Preparation, sharp position measurements and matched copies are supplied.

## 1 · Why the reduction is exact

Each of the six edges is visited once in a period of three writes. Between two specified positions a visitor on a tree has at most one route in that period. A detour would repeat an edge. The contact order can forbid even that route.

* With one charged visitor and all other letters neutral, its position fixes every electric price on the [tree](../../dynamics.py) with the exterior held fixed.
* At a visitor contact, staying or crossing multiplies the remaining word by a scalar depending on position and permutes its labels. A contact away from the visitor acts unitarily on the remaining words. The idle phase also depends only on position.
* Hence the block K from i to j in one period obeys K†K = Pᵢⱼ I. The probability Pᵢⱼ is independent of the remaining neutral information, even after a specified earlier history. This argument needs a sharp position at each end of each period. A two-period unobserved gap allows interfering routes.

For a first distribution f the history probability is fᵢ Pᵢⱼ Pⱼₖ Pₖₗ Pₗₘ. Thus every statistic of these paths can be predicted from seven frequencies and the fixed contact calibration. The reduction also holds for any number of successive monitored periods. Individual paths remain random. Earlier measurements on separate copies can still be informative about f.

## 2a · A control with the entire first distribution matched

Number the 20 words with three uppers lexicographically from zero. E(i,j) exchanges basis words i and j and is zero elsewhere. Use the following seven signed variations, chosen after examining the response matrix.

    (17,2) (7,6) (12,7) (15,11) (4,3) (8,2) (19,0)

All seven leave the release word probabilities, exterior 1256, individual odd frequencies and [exchange, current and pressure profiles](../row_23/neutral_stress.md) unchanged. Each pair differs inside 34 and spans more sites than any of these local profile operators. This matches the release readings only.

Let M contain the changes in the first six position probabilities at 57 under these variations. Solve M₁:₆ c = M₇ and set L = E₇ − Σ cᵢ Eᵢ. The launch tables are I/20 ± L/40. The [224-bit calculation](test_path_precision.py) encloses the determinant away from zero and Σ|cᵢ| below 1.7. No row involving the last pair involves a previous pair, so the absolute row sums are below 1.7. Both tables have full support. Reversing the signs of basis words 2, 4, 7, 15 and 19 conjugates L to −L. The tables have identical spectra and entropy.

The exact solution fixes six frequencies, and normalization fixes the seventh. At the omitted stop, the joint X return effect has overlap greater than .02084 with L, giving a gap above .001042. The [receipt](path_memory.json) prints approximate coefficients. Only the defining solve gives the exact equalities.

## 2b · Consequence for a proposed geometry

**No nonconstant reading of this monitored probability law can depend only on the launch profiles on all full-support preparations.** Around each such preparation, sufficiently small combinations of the first six variations preserve positivity and the specified launch readings. Invertibility of M₁:₆ lets the first distribution move in all six independent directions there. A reading determined by both descriptions must therefore be locally constant on the image of the full-support preparations. This image is convex, hence connected. Continuous readings extend to the boundary by mixing with the uniform blank. [A one-stop bound](first_charge.md) still detects exactly zero exchange at infinite precision.

This conclusion applies to the fixed chart, sharp detector, registration and cadence above. It permits other preparations, additional comparisons and a response to a longer history. In particular the skipped comparison detects information absent from the five monitored positions. It still needs its own control for material scattering before being interpreted as a physical area or a clock change. The [two-centre experiment](layer_aperture.md) requires an independent measurement on the same source.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.path_memory` from RER.
