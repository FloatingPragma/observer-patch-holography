# Can a hidden excursion still explain the fourth observed site?

### Measurement plan

The 440 funded journal visits 440, 419, 429 and 430 by its fourth payment. The cross-survey already contains these four plus the independently weighed source 276. Test the path against a smooth radial force and an arbitrary background acceleration in one fixed direction in a stationary Euclidean geometry. The orbit must fit in an affine space of dimension at most three through 276, including everything between records. The initial displacement and velocity, together with the background direction, span an invariant space.

For a new held comparison, take both donor preparations from 258 and 78. Select their first four distinct nonsink sites from the original signed flight. Add the fifth distinct site as a test of a freely chosen centre. Survey these five and 276 also at 440, buying all pair ranges immediately at launch and at actual receipt at the fifth distinct site. Use doses 48, 96 and 384. Enclose variations with the same independent 2% length allowance. In the limiting work ruler independent sites have independent relative displacement vectors. Quantify the minimum number of independent background acceleration directions needed for any such continuous fit on these records.

### What the invariant space means for a flight

Call the measured source position D. In a stationary Euclidean work reconstruction, test a smooth trajectory satisfying x″ = k(t)(D−x) + B(t). The central strength can vary with time or distance and includes inverse-square attraction. Allow any additional acceleration B(t) in a fixed m-dimensional space U, with arbitrary time dependence and magnitude. Every position on the orbit must lie in the affine space through D spanned by x(0)−D, the initial velocity and U. Its dimension is at most m+2.

For the proof, project x−D on a unit vector perpendicular to this proposed space. Its initial value and derivative are zero. The projected background is zero. The normal component therefore obeys y″ = −k(t)y, whose unique solution with those initial data is zero. On a finite nonsingular smooth flight with bounded k, Grönwall’s inequality applied to (y,y′) proves this directly. Each normal gives the same conclusion. This restriction holds between sampled landings and for any positive assignment of elapsed times. [Checked scalar uniqueness theorem](Difference.lean)

There are two distinct tests. Large affine rank directly excludes mapping these work lengths exactly into a flat three-dimensional space. Even in a higher-dimensional Euclidean reconstruction that accepts the distances, a trajectory driven by one fixed central source and one background acceleration direction must lie in a three-dimensional affine space through that source. A trajectory whose measurements require greater rank excludes that force account. A curved range reconstruction or a changing set of background directions has different implications. Neither test measures a physical G.

### The readings

| Launcher | Donor | First five distinct recorded sites, in order | Transfers through the fifth |
|---|---|---|---:|
| 258 | 26 or 268 | 258, 293, 281, 286, 283 | 5 |
| 440 | 26 or 268 | 440, 419, 429, 430, 425 | 5 |
| 78 | 26 | 78, 77, 88, 67, 4 | 4 |
| 78 | 268 | 78, 77, 88, 67, 70 | 4 |

On each of the six flights, the observers' 15 purchased squared ranges agree exactly between launch and the fifth distinct landing at each of the three survey doses. The fifth stop at 78 changes when the donor changes, with the same deposited unit. The readout tests each actual history separately. The native settling of a survey copy begins at the recorded flight cut; the independent reader also checks that ordinary clearance there reproduces the remaining signed payments of the original flight.

Across all 18 flight and dose comparisons, including independent ±2% variation of every length:

* The source sits at least **0.6995 work lengths** outside the affine span of the first four visited sites. The fourth distinct stop already excludes one fixed background direction around 276.
* The fifth stop sits at least **0.7241 work lengths** outside the affine span of the first four stops. Moving the putative centre to another location cannot place this orbit in any three-dimensional affine space.
* All five stops together with 276 have affine rank five. The source sits at least **0.6827 work lengths** outside the four-dimensional affine span of the five stops. On a stationary Euclidean work ruler a central force around 276 would therefore require extra accelerations spanning **at least three independent directions** during each of these flights. This is a necessary condition. The test has no instrument identifying such additional accelerations.

For the error check write the squared norm of an affine contrast with coefficients summing to zero as −∑ᵢ<ⱼ cᵢcⱼ dᵢⱼ². Each sign pattern fixes which endpoint of each length interval minimizes that quadratic form. The reader checks every pattern, uses exact rational elimination on its Gram matrix and minimizes over the remaining coefficients with the tested point’s coefficient fixed to one. This gives a certified lower height for every allowed length assignment. In the limiting work ruler the vectors eᵢ−eᴅ of N distinct nonsource sites are independent in the positive definite inverse-door metric. An orbit through N such sites then needs at least N−2 independent background directions in this class of accounts.

The measured stability at the two survey cuts supports testing a stationary ruler. Inferring a time-varying geometry between the cuts requires another comparison. The calibrated work metric, identity of freely falling matter and conversion of observer credits into physical durations are separate premises of OW-26. [Native range purchases](longer.json.gz) · [Signed range and rank checks](longer_read.py). Run `python3 -IB longer.py` in the simulator environment and `python3 -IBS longer_read.py` for the independent reader.
