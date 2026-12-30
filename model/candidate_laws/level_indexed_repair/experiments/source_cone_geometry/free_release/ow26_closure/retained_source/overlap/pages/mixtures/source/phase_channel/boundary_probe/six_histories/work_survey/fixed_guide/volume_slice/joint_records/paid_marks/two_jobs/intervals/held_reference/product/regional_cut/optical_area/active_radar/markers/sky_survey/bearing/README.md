# How far from its surveyed position does a signal appear?

M surveys the positions of stations L and R independently of their optical replies. On the 96-grant work ruler, the straight directions to the stations are **62.62° apart**. When M sends a request at its 40th credit, the signals from L and R arrive 75.48° apart for the writer word 00. For word 11, they arrive on the same door in the same receipt. M’s survey gives the same station separation in both cases. All angles here are defined by the six-buyer work ruler. [Matched receive-cut survey](../README.md)

| Writer word | L–R angle between the two arriving doors | Minimum error of at least one of the two point bearings | Minimum error of at least one of the three point bearings, including Z |
|---|---:|---:|---:|
| 00 | 75.48° | 6.43° | 10.83° |
| 01 | 75.05° | 6.22° | 26.54° |
| 10 | 74.70° | 6.04° | 26.70° |
| 11 | 0° | 31.31° | 31.31° |

To read the table, let θ be the separation of two surveyed directions, φ the separation of the two incoming doors, and ε the maximum allowed angular error per direction. The triangle inequality gives |θ − φ| ≤ 2ε. This holds however M rotates its instrument. The last column takes the strongest of the three station-pair inequalities. These are lower bounds, rounded to the nearest hundredth of a degree. The 48-grant check measures a station separation of 62.03°. The corresponding two-station error bound on 11 is 31.02°.

Even an astronomer who distrusts the surveyed station positions can test whether one pair of fixed directions explains all three launch marks. Two measurements of the pair can differ in separation by at most 4ε if every direction is accurate to ε. On each writer word, at both survey doses, at least one reading needs **more than 18.6°** tolerance on this instrument’s angular scale. This calculation permits a different rotation of the receiving frame on each shot.

The point-bearing interpretation assigns the centre of an incoming port to a distant station. A wide angular aperture or a signal that changes direction at its last relay can produce a large discrepancy under this interpretation. The signed records identify that last relay. Attributing a residual to gravitational light bending would require a calibrated propagation and angular response around the same independently weighed source.

[Question fixed before the comparison](PLAN.md) · [Finite angular bounds](Bearing.lean) · [Reader of the surveys, source reports and arrivals](read.py). Run `python3 -IBS read.py` and, from the RER Lean project, `lake env lean /absolute/path/to/Bearing.lean`.
