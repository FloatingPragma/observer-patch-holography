# Can five observers use their work prices as a flat three-dimensional map?

Station 0 measures ranges to launchers 1 and 2 on bounded Level 202. The first flight from 1 goes through 4 in the ordinary preparation and through 6 after the 96-grant source pulse. All five can price work at each other's stations. If those ten prices measured ordinary Euclidean squared distances, the five sites could be placed in three spatial dimensions with those distances. **Every such placement misses at least one reading by more than 8% of the largest squared range in the survey.** The result holds on both preparations at both budgets. [Five stations selected for the test](FIVE.md) · [Bilateral purchases](bids.json.gz)

| Source at 0 | Ruler purchase | Necessary maximum error in squared work units | As a fraction of the largest squared reading, rounded down |
|---|---:|---:|---:|
| Quiet | 24 | > 0.123 | > 9.4% |
| Quiet | 96 | > 0.121 | > 8.3% |
| Paid 96 | 24 | > 0.118 | > 8.5% |
| Paid 96 | 96 | > 0.122 | > 8.1% |

### Why a larger purchase cannot give an exact flat chart

Keep the finite aperture fixed. Its working contacts are reciprocal and each component has an exit to a collector. Let A count working contacts and set L = 3I − A. The positive quadratic form of L is the sum of squared differences along working bonds plus the squares at boundary doors. A zero value would force the same zero at every working station connected to an exit. The maximum absolute row sum of L is at most six. Its eigenvalues are therefore positive and at most six.

Let C(i,j) count the issues at i when j buys k grants from a stable preparation. Each payer's three cyclic doors receive equal shares of its issues up to a bounded last turn. Each working station ends with zero or one stored unit. Conservation at each station therefore gives L C(·,j)/3 = k eⱼ + b, with b bounded independently of k on this fixed chart. Consequently C(·,j)/(3k) tends to L⁻¹ eⱼ. The resulting limiting squared work range Wᵢⱼ equals (eᵢ − eⱼ)ᵀ L⁻¹ (eᵢ − eⱼ). This derivation covers both source preparations with the same contacts and collector. [Law and drainage](../../../../../../../opening.py) · [Range purchases](README.md)

Choose any five distinct working sites. For every vector x supported there with coordinate sum zero and squared norm one, −xᵀWx/2 = xᵀL⁻¹x ≥ 1/6. In any placement of five points in Euclidean three-space there exists such an x whose weighted position sum vanishes. The squared Euclidean table has zero quadratic form in that direction. If every off-diagonal squared range could change by at most ε, the absolute row sum of the error matrix would be at most 4ε. Hence 2ε ≥ 1/6. **At least one squared range must change by 1/12 squared work unit or more, even in the infinite-purchase limit.** This statement applies at a fixed finite aperture and with the stated price normalization.

The finite surveys give stronger bounds for the five named sites. For each measured table D the independent reader uses exact rational pivots to verify that −D/2 exceeds 2ε times the identity on the four-dimensional sum-zero subspace, for the ε in the table. A genuine three-dimensional control fails that exclusion, and a five-vertex regular simplex has the known threshold. Run `python3 -IBS dimensions.py`. [Exact calculation](dimensions.py)

These readings determine a common operational work distance. An observer who uses them as exact straight-line separations in a single flat spatial chart makes a falsifiable prediction that the ten purchases exclude. Curved geodesic distances, distances defined by independent light returns, and a three-dimensional description valid only after averaging have different predictions. The test leaves all three available. This narrows the ruler premise for OW-26 and OW-27 without assigning a spacetime dimension to the screen.
