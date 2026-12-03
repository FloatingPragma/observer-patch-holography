# Can the two stocks from a strict birth remain together at rest?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

A prepared weak singlet can remain in the **two forming cells** with the links open. It has one stationary stock at each cell and an excess phase energy of 86 exchange units on the vacant laboratory reference. The direct launch from the two original mouths has exactly zero amplitude in this confined sector. Its fresh detector records show escapes. The result concerns the two-stock material preparation. Whether the original enclosing defect follows it, and whether an inertial observer would assign it zero spatial momentum, need separate readouts. [Raw receiver data and exact certificate](stationary-pair.json)

## Direct release from the original mouths

We used the registered Level 13 pair born at 1,002,002 and the Level 202 pair born at 1,431,127,786. Place the coherent two-stock weak singlet on the two reported mouths on the vacancy reference. All interior bonds and the four reciprocal contacts to the immediate neighbours are open. The observation region also includes those neighbours, with the outermost boundary held fixed. No additional action is taken during release. At exposures 0, 1, 2, 4 and 8, observers compare how many of the two stocks lie outside the two forming cells. A matched arm parks just the four outward contacts. These are fresh simulated detector cohorts sharing the archived source identity, not repeated measurements that force the trajectory. [Replay](stationary_pair.py)

| Geometry at exposure 4 | Both inside | One outside | Both outside | Fraction with any outside, joint 99% interval |
|---|---:|---:|---:|---:|
| Level 13, open | 16,757,075 | 20,124 | 17 | 0.1169–0.1233% |
| Level 202, open | 16,757,142 | 20,057 | 17 | 0.1165–0.1229% |
| Either geometry, parked exterior | 16,777,216 | 0 | 0 | 0–0.000055% |

The words “one outside” report spatial separation from the forming region. The full two-stock arm stays in the weak-singlet sector under the declared operations. These observations establish leakage from the original region. They do not establish the two stocks' mutual distance in an observer's reconstructed space.

## Which preparations can stay exactly confined?

Let $H$ be the exchange-plus-contrast generator restricted to the forming region, in units such that $2H$ is integral. Let $P$ read the coefficients with a stock on an outward mouth. Each exterior port in this test has a unique inside mate. A one-stock crossing from a configuration with both initially inside has a unique predecessor for the observed external port and remaining inside stock. Hence no leakage over an interval requires $P H^j\psi=0$ for all $j$. Equivalently this preparation must be in the kernel of the stacked readout rows. The rank of the integer rows over a prime field is a lower bound on their real rank.

The two-stock readout has rank **66 of 66** in a single 12-port cell with all three external mouths open, for either the weak singlet or the symmetric sector. Over both forming cells the rank lower bound is **272 of 276**. We exhibit four independent integer vectors in the kernel, making the latter rank exact on both geometries. Each vector is a product of one of the two icosahedral compact modes on the first cell and one on the second, in the relevant two-stock sector. Every mode vanishes at all three mouths of its own cell. Exact matrix multiplication gives $2H\psi=172\psi$. Thus the four vectors have the same phase energy and remain confined even when the arbitrary exterior beyond the measured neighbourhood is attached. Neither the intercell bond nor any outward one acts on them. [One-stock compact modes and exact exterior-coupling result](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/COMPACT_EXCHANGE.md)

The overlaps of all four vectors with the direct mouth launch vanish exactly. One inward swap on each side and a joint compact projector give acceptance **1/9**. Conditional on accepting that preparation, both forming readers record one stock at every tested exposure, with zero outside detections. Independent vacuum-reference phase counts resolve the 86-unit line. The value is the sum of two isolated 43-unit single-stock gaps. Observation of the held pair therefore does not establish an energy of binding between the two cells.

## What the missing comparison still requires

The newly prepared pair is stationary on the **material** readers in the stated apparatus. The settled contour that originally read −2 at both ends of the Level 202 example changes under allowed enlargements in the independent archive audit, so that contour is unavailable as a conserved label for the original full defect. Exact material confinement does not supply a second independently clocked physical range, bearing or recoil observation. An application to physical rest mass needs a persistent excitation with those comparisons on the same preparation. [Independent winding audit](../../openwave/row_02/defect_comparison/candidate_identifiability/tagged-rims.json) · [Observer-relative position and velocity tests](../../spacetime/RELATIVE_MOTION.md)

Replay from the reverse-engineering-reality checkout.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.stationary_pair --verify
```
