# Which curved plane fits the measured flight?

A free payment from U (…788132) went through V (…788043) and Y (…788058). The donor-formed source led to F (…788063). Both the vacant and directly stocked preparations led to O (…788053). Disposable copies of each detected flight bought distances among these stations and C at the same funding. At each collar and dose the resulting ruler agrees across all three preparations.

**Can C and the positions on even one of these flights lie in a single plane of constant curvature?** Use only C, U, V and Y to calibrate the plane. Their six measured lengths admit exactly two curvatures, one spherical and one hyperbolic. The distance from V to the final station rejects both on each individual flight. This analysis was chosen after the purchases. The calibration omits the final station. The [registered acquisition](../PLAN.md) separately reserved a 192-grant dose.

| Work dose | Collar | Spherical curvature | Hyperbolic curvature |
|---|---|---:|---:|
| 48 | 14 and 18 | +3.485869 | −61.910950 |
| 96 | 14 and 18 | +3.460569 | −57.384248 |
| 192 | 14 | +3.446345 | −54.906512 |
| 192 | 18 | +3.447804 | −55.837513 |

Curvatures are per squared work length. They describe the first four sites only. At 96 grants the results for the omitted distance are as follows.

| V to final station | Two spherical predictions | Two hyperbolic predictions | Purchased distance |
|---|---|---|---:|
| F, donor-formed | 0.302386 or 0.860457 | 1.002061 or 1.101121 | 0.993031 |
| O, vacant or directly stocked | 0.386303 or 0.657649 | 0.870432 or 1.083283 | 0.987772 |

The purchased distances from C and U to the final station allow two placements, one on each side of the line through C and U. These give the two predictions in each cell. The nearest candidate over **every** tested dose, collar and final station misses by more than 0.0035 work length with the other input lengths fixed. On the formed 96-grant flight the nearest misses by more than 0.0090. We do not propagate an uncertainty in converting the other work lengths into physical distances.

## Why the curvature search is exhaustive

Let k be the square root of the curvature magnitude. A spherical realization of the four calibration sites requires the matrix with entries cos(k dᵢⱼ) to have rank at most three. For the hyperbolic plane use cosh(k dᵢⱼ), the Gram matrix of future unit vectors for the Lorentz inner product with positive time convention. A zero determinant suffices here. The strict triangle CUV is realizable and nondegenerate at each candidate. Its three vectors form a basis. Solving for Y from its three products gives a fourth unit vector by the zero determinant. In the hyperbolic case its positive product with C chooses the future sheet. The spherical case checks all distances are shorter than a half-circumference and the base triangle has perimeter less than a full circumference.

The [reader](read.py) uses 180-bit interval arithmetic. For 0 ≤ k ≤ ½, it certifies the nonzero determinant of the three-vector Gram matrix based at C after dividing each entry by k² and removing the singularity at zero. At zero the entries are the Euclidean dot products (dᵢC² + dⱼC² − dᵢⱼ²)/2. Elsewhere it expands the four-vector determinant into a finite sum of cosines or exponentials. It certifies the sign on intervals or proves monotonicity and brackets the unique zero. Each root interval has width below 10⁻¹² in k. The spherical search covers the shortest-arc bound π/dₘₐₓ. For k ≥ 16 the leading hyperbolic exponential strictly exceeds the sum of the absolute values of the remaining terms on every tested calibration quartet.

**Physical scope.** The test treats simultaneous work ranges as intrinsic shortest distances on one ordinary complete spherical, flat or hyperbolic plane. It also applies to a totally geodesic plane in a simply connected spatial space of constant curvature. A spherically symmetric reconstruction may have spatial curvature that varies with radius. Its meridional planes need not have constant curvature. Time-dependent ranges, paths with steering or angular momentum exchange, global identifications that shorten paths, and other calibrations between work and proper distance also require their own tests. Both source controls fail the same plane test. Assigning the discrepancy to a gravitational force would require a separate source-to-motion implication.

Run `python -IB read.py` in the project environment with `python-flint`. The reader rebuilds all fifteen relevant distances from both ends of the enrolled work purchases on all three source preparations. The [acquisition reader](../read.py) also checks their gross bills, bids and all three launched paths.
