# Distinguish changing event density from curvature on one clock direction

**Five short intervals inside one larger interval cancel the first and second derivatives of a smooth marker density.** All six clocks have the same local orientation up to parallel transport. This removes one calibration burden in the [single curvature comparison](one_ricci.md). Proper durations, placements and a controlled short-distance limit remain essential.

[Finite identities and error bound](FiveCentres.lean) · [Flat and de Sitter checks](test_five_centres.py) · [Bisected interval identities](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/BisectedDiamonds.lean)

## The local observation

Fix a small geodesically convex region in a smooth four-dimensional spacetime. Use the direction W of the [one-component test](one_ricci.md) at its centre. A freely falling clock marks two tips ±h/2. Count distinct agreed events in the intersection of the first tip's future and the last tip's past. Use the expected count divided by πh⁴/24. This normalization uses the clock's own proper duration. Require a single positive twice differentiable mean marker density m relative to proper four-volume on all six intervals of a given arm. Neither independence nor Poisson sampling is needed for this expectation.

Write H for the covariant Hessian of m and S for the sum of its three spatial diagonal entries in the clock frame. For the large interval the [volume expansion](https://arxiv.org/pdf/hep-th/0703098#page=7) and Taylor expansion give

    P=m+h²[m c+H₀₀/120+S/60]+o(h²),       c=[6 Ric(W,W)−Scal]/180.

The leading second moments in the flat diamond are h²/60 along time and h²/30 along each spatial axis. These follow by integrating balls of radius h/2−|t|. The linear term vanishes by symmetry at leading order. Normal-coordinate volume corrections and displacements of the light boundary first enter the constant-density integral at relative order h², so their products with the density gradient are higher order.

## Replace the central smaller interval by five

Use normal-coordinate displacements from the common centre in the W frame. Let λ=1/8, a²=(1−λ²)/15 and b²=(1−λ²)/8, with a,b positive. At each displaced centre mark an interval of proper duration λh along parallel-transported W.

* Place one centre at h(a,0).
* Place four at h(−a/4,b nᵢ), where the nᵢ are the unit vectors toward the vertices of a regular tetrahedron.

Every smaller interval fits for sufficiently small h. The largest sum of absolute time offset, spatial offset and half-duration is below .478h in the flat limit. Curvature corrections fit the strict margin. Average the five counts after normalizing each by π(λh)⁴/24. Call the result Q.

The five offsets have zero mean. Their time second moment is h²a²/4 and their spatial second moment matrix is 4h²b² I/15, with zero mixed terms. Hence

    Q=m+λ²h²[m c+H₀₀/120+S/60]+h²[a²H₀₀/8+2b²S/15]+o(h²),
    Ric(U,U) = lim 18(P/Q−1)/[(1−λ²)h²].

The last equality uses the static spherical projection for W. The density cancellation itself holds for any W. Evaluate the normalized limit separately on the two arms before taking the drive derivative, or bound the differentiated remainder. In particular the blank Ricci value is −3 in unit de Sitter. A raw sign without blank subtraction cannot test its change.

**Why five?** For a linear average of equally short, parallel intervals with the same leading orientation, cancellation for arbitrary density gradients requires zero mean offset. Cancellation for all Hessians requires a full-rank four-dimensional second moment. With n points and zero mean, the offsets span at most n−1 dimensions. Five attain the minimum in this class. If the marker density is locally constant, one concentric smaller interval suffices.

## Controls and precision

In flat spacetime take the smooth density 1±(2t−3x+y−z+5t²+6x²+4y²+2z²+tx−2yz) near the origin. The uncorrected concentric comparison tends to a false reading of ±8.7. The five-centre comparison returns zero for either sign. The [tests](test_five_centres.py) integrate the flat polynomial and the exact static de Sitter volumes independently. Removing the time-displaced centre leaves a first-moment error growing as 1/h in the inferred curvature.

For K=(1−λ²)h² and an estimate d>0 of m, the error in (P−Q)/(K d) as an estimate of c is at most

    (ε_P+ε_Q+|c|K ε_m)/(K d).

Include expansion, count and normalization errors. One can use Q for d with its own density error bound. [Lean](FiveCentres.lean) verifies cancellation of both Hessian terms and the finite bound. Mean offset error must be o(h²) against an unrestricted gradient, and second-moment and normalized count errors must be o(h²) for the limit, or corrected with explicit allowances. The ratio is of expectations. An individual trial can contain no events. The short intervals have 1/4096 of the leading four-volume. Increasing sample size alone cannot repair a wrong event identification.

This test requires geometric placement and a common smooth marker population. It does not turn journal versions, selected detector clicks or causal links into calibrated spacetime events. It does not assume that the Level 202 archive resolves the limit.
