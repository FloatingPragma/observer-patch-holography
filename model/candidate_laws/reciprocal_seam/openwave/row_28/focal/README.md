# Can a single detector miss first contact?

**Yes. Three of six two-station comparisons start a full appointment earlier when the same holders check their other gateways.** The four stations belong to the [six-clock geometry](../clock_ring/README.md) before the seventh station was added. At A the holder is observer 0. Indeed the A launch reaches another gateway at C on comparison two while the originally selected gateway there stays quiet until comparison three.

Each station can recover the earliest response available over all linear combinations of its incident electric kicks from two launch directions and two receiving directions. The resulting four-station times cannot all be direct optical distances on a static de Sitter patch, even with unknown nonnegative delays at each station. This tests the direct interpretation of these particular marks. It does not exclude a vacuum geometry reconstructed from other observations.

[Exact replay](read.py) · [Record](record.json) · [Tests](test_focal.py) · [Scalar comparison proof](Convex.lean)

## How a reader checks every local direction

Take the six-clock experiment's stations A, B, C and P. Use one trivalent holder of each original seam. Keep the original seam first. Of the two other enrolled gateways select one so the chosen two at each station use no owner of another station's chosen two. The third is a check. These choices are retrospective.

| Station | Holder | Gateways in the original survey order of labels, selected pair first |
|---|---:|---|
| A | 1597151118 | 174,181,186 |
| B | 1597150339 | 0,2,5 |
| C | 1597172099 | 320,318,316 |
| P | 1597150784 | 65,66,67 |

Use the [same charged swap and parked copy](../clock_ring/measure.py) on separate preparations for every chosen seam, in both signs. Three positive spectators balance the charged stock. Orient the three-unit flux difference outwards at the named holder. At the other holder record each outward difference. The release surveys fix the aperture. The kicks and subsequent c2 field comparisons are simulated follow-ups under c3. The replay compares the exact recurrence with the Collider step on all twelve seams, checks the six original first responses against the receipt, and checks the third direction at both ends. A return through comparison three cannot depend on the missing exterior under the [aperture bound](../clock_ring/README.md#one-timing-table).

For each pair of stations let M be the three-by-three response at a given comparison, with source directions indexing rows. Each row sums to zero. The source transfers no charge at the receiving holder and the registered free step preserves divergence. Each column also sums to zero because the free electric response to a resting launch is a polynomial in the symmetric K = C A⁻¹ Cᵀ. Thus the leading two-by-two block determines every entry. This works at all delays with distinct, nonadjacent trivalent holders on a finite c2 chart. The two-dimensional space is the local zero-sum subspace. No physical polarization assignment enters the argument.

A scalar combination of the four readings can detect the first nonzero block. Use weights (1,√p) and (1,√q) at the two holders for distinct primes p,q. All responses are rational at every finite comparison. The four coefficients 1,√p,√q,√(pq) are linearly independent over the rationals. In fact squaring a putative √q = a + b√p forces ab = 0, and neither q nor q/p is a rational square. Consequently this scalar vanishes exactly when the block is zero. Reversing the roles gives the same reading. Equal square roots could miss a skew block. This is postprocessing of separate paired observations, with no uniform precision claim.

## What changed on Level 202

For this experiment simple integer weights (1,2), (1,3), (1,5), (1,7) at A, B, C, P respectively also work. Divide by the product of the two weight sums so per-reading absolute errors do not increase. The smallest absolute leading signal is 1/864. Errors at most 1/10000 in each parked-subtracted entry allow a threshold of 2/10000. These are requirements on the detector. Earlier entries vanish exactly.

| Pair | Original one-seam response | First full response | Rank at that response |
|---|---:|---:|---:|
| AB | 2 | 2 | 1 |
| AC | 3 | 2 | 1 |
| AP | 2 | 2 | 2 |
| BC | 2 | 2 | 1 |
| BP | 2 | 1 | 1 |
| CP | 2 | 1 | 1 |

For example the AC block at two is [[0,−1/54],[0,1/54]]. The CP block at one is [[0,0],[1/6,0]]. The pole's early mark is visible through the second C launch. Reciprocity gives the same timing for the reversed source and receiver settings. These are free comparison counts since release, allowing prompt reciprocal half-returns by the original linear protocol. No proper durations were measured for the new channels.

## The focusing test

Suppose all six numbers are travel times in one common optical unit. Let each measured time be a direct optical distance d plus arbitrary nonnegative endpoint delays, one at each station. Half of a source and receiver delay sum at a station would have this form on a reciprocal return. A [static de Sitter patch](../lapse_line/README.md#what-a-stationary-line-determines) has hyperbolic optical geometry. Its flat limit is Euclidean. Both have the squared distance comparison

    d(X,Q)² ≤ (1−t)d(X,B)² + t d(X,C)² − t(1−t)d(B,C)²

at fraction t on the direct BC segment. In hyperbolic space of curvature −k² the Hessian of half the squared distance at range r has radial eigenvalue 1 and transverse eigenvalue kr coth(kr) ≥ 1 from the polar metric. Integrating twice along BC gives the displayed bound. Flat space has equality.

BP + PC = BC in the measured times. The triangle inequality forces zero delay at P and P on the segment BC. P cannot coincide with B or C since then the delay of that endpoint would be one whereas its measured time to A equals AP. For interior P the comparison gives d(A,P) strictly below the larger of d(A,B), d(A,C). The latter are both at most d(A,P) because the three measured A times agree. This rules out the interpretation without choosing a curvature or a centre.

**Tolerance.** Even absolute errors of 1/1000 in each of the six times cannot rescue it. Write x = d(B,P), y = d(P,C), c = d(B,C), z = d(A,P) and L = 2.001 minus the A delay. The timing boxes and triangle inequalities give x,y ≥ .496, x+y−c ≤ .003, x+y+c ≤ 4.004 and L ≤ z+.0035. At t = x/(x+y), let u = d(P,Q), v = d(A,Q). Put Δ = (x+y)²−c². The two comparisons give

    u² ≤ xy Δ/(x+y)² ≤ Δ/4,
    L²−v² ≥ xy c²/(x+y)² ≥ xy − Δ/4.

Hence u < .055, L²−v² ≥ .243013 and L−v ≤ .0585 since z ≤ u+v. But L+v ≤ 4.002. [Lean](Convex.lean) checks the box reduction and final contradiction. No hand precision from the earlier experiment is assumed for these new appointments.

The result establishes complete local timing for this linear electric repertoire. A seam kick spans two owners. Treating every kick at a holder as a point source at the same optical station requires independent justification. Spatially extended antennas, path-dependent delays or a different effective ranging instrument can change the comparison. The early marks alone supply neither a radial free clock nor a proper horizon area.

From the RER root with the sibling Collider checkout or OPH_COLLIDER, run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/focal
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.focal.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Convex.lean")
~~~
