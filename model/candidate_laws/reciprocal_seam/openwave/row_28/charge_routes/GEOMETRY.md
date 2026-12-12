# Can one observer have access to enough of the sphere?

[Conditioning on observer 0’s first 7,904 updates](../sealed_loads/frontier/README.md) gives a reach above 99.7% except on a set of probability below 10⁻¹⁰⁰ under independent preparation. One isolated memory at the proposed quarter area then misses more than 9.75% of uniform late questions on the stated classes. The comparison gives no probability for a fixed seed.

Use the [uniform spherical carrier](../../../../../../model/executable_model/spherical_carrier.py) at fixed Level 202. Consider first the **independent draw** interpretation of the [source probabilities](../../../SPEC.md#material-repair-and-booked-measurements). Each of the two endpoint offers of each gateway has probability 15/16. The initial loads are independent with original-single probability 5/7. The held halves on different original singles give independent sharp charge probabilities 3/5, 1/5 and 1/5. The enrolled paths, admitted operations and [serial comparisons](README.md) then determine the readings. The full carrier statement below is a theorem about that ensemble.

Let N = 20·4²⁰². Except on a set of preparations of probability less than 10⁻¹⁰⁰, **each observer whose journal reaches more than 367,001 origins** belongs to the same component of size at least 0.93 N. In that component, for the actual numbers of each measured charge in the preparation, the [serial comparison](README.md) distinguishes more than exp(0.56 N) placements. The rates are per owner of the **whole sphere**, including any owner the receiver cannot reach.

Observer 0's certified version 7,904 contains [91,149,110 origins](../../../runs/level202-r7904/level202-central.json). This meets the deterministic size premise. The probability bound is on a **joint failure in an unconditioned ensemble**. Conditioning on an arbitrary archived prefix can change probabilities. The release uses keyed pseudorandom draws. We have no statistical identification of that seed or its unseen completion with a typical full-sphere draw. No slice density enters the proof.

[Integer and rational comparison](estimate.py) · [Bounds](bounds.json) · [Finite scalar steps](Routes.lean)

## What can close a route?

Owner sites are the little triangular faces. In the triangulation retain a side as a barrier when its gateway is missing. The barrier probability is p = 1−(15/16)² = 31/256. Distinct sides have independent offers on the stated branch. There are V = N/2+2 vertices, maximum degree six. For length k ≥ 3, the number of simple circuits of sides is at most

    V · 6 · 5^(k−2) / (2k).

Choose the initial vertex, the first step, then k−2 steps without reversal. The final edge is forced. Each circuit has two traversal directions and k starting vertices. Set x = 5p = 155/256, b = 6V/(50N), L = 1,024. A union bound on all missing circuits longer than L gives

    N b x^(L+1) / ((L+1)(1−x)) < 10⁻¹⁰⁴.

### A local area bound in numbers of addresses

Use equilateral triangles of side one **only for counting**. Pick a vertex on a short circuit. One original icosahedron corner has piecewise-linear nodal coordinate at least 1/3 there. This coordinate is one at that original corner, zero at the other original corners and affine on every original face. It changes by at most 2⁻²⁰² along a little side. Thus the whole circuit lies strictly inside the five-face star of that corner. In that chart one side of the circuit bounds a disk inside the star. This is the small disk counted below. The other side contains the rest of the sphere.

Develop the cone of angle 5π/3 into the plane by multiplying polar angles by a = 6/5 and preserving radii. This homeomorphism multiplies area by a and increases lengths by at most a, also for paths through the tip. Its image of a simple circuit has length at most ak. If its axis-aligned box has widths w,h, the total variations of x and y are at least 2w and 2h. Their Euclidean norm is bounded by the length (triangle inequality for the integral of absolute component velocities). Thus the planar area inside is at most wh ≤ (ak)²/8. Undo the area factor and divide by the area √3/4 of a little triangle. The disk contains fewer than 0.35 k² owners. Even at L the disk contains at most 367,001.

Let F count the union of all such small disks for missing circuits of length at most L, counting each owner once. Summing areas, including repetitions, gives

    E[F]/N ≤ 0.35 b Σ(k x^k, k≥3)
           = 0.35 b (x/(1−x)² − x − 2x²) < 0.055.

Changing one side's availability can change F only through disks of circuits using that side. Choose the same star about one endpoint of this side for **all** those circuits. In its planar development their boundaries, hence their interiors, lie within radius aL/2 of the mapped endpoint. Each boundary point can be reached along the shorter arc. The disks identified in different stars are the same because only one side of each curve can contain fewer than half the faces of the sphere. The union covers fewer than π(aL/2)²/(a√3/4) < 3,000,000 owners. This bounds the change in F even when many circuits share that side.

For completeness, reveal the 3N/2 independent sides successively. Each difference of the conditional mean of F has conditional mean zero and lies in an interval of width at most B = 3,000,000, by coupling the remaining draws identically. The log moment generating function of a centred variable in an interval of width B has second derivative at most B²/4, since that derivative is a tilted variance and the squared distance from the interval midpoint is at most B²/4. Its value and first derivative vanish at zero. Integrating twice, multiplying the successive bounds and applying the exponential Markov inequality optimized over the exponent gives

    Pr[F ≥ 0.07N] ≤ exp(−2(0.015N)² / ((3N/2)B²)) < exp(−400).

### Why this locates a receiver

Outside these two exceptional events, choose any two owners outside the union. If they were in different components, take the boundary of the first component. Its sides are missing. The number incident at any vertex is even because the incident triangles, read in circular order, enter and leave the component equally often. Split this finite set of sides into edge-disjoint simple circuits. A transverse path between the two owners crosses the boundary an odd number of times, hence crosses one of the circuits oddly. One owner lies in its small disk, a contradiction. Thus all uncovered owners belong to the same component. Every owner inside a missing circuit is confined to that disk by the absent crossings. This proves both the size and the receiver assertion. The derivation uses adjacency alone, with no assumption about light travel in a background metric.

## How many charge arrangements does that receiver distinguish?

Condition on the offer graph. The large component has m ≥ 0.93 N owners. If s is the number of original singles, the same concentration argument for independent indicators of width one gives

    Pr[s < 0.70m] ≤ exp(−2m(5/7−0.70)²) < exp(−400).

For the s selected positions let u count charges other than +1 in units of e/3. Except with probability exp(−2s(2/5−1/3)²) or less, u ≥ s/3. On these two good events each particular ordered charge word has probability

    (3/5)^s 3^(−u) ≤ exp(−s(log(5/3)+log(3)/3)) < exp(−0.57N).

The probabilities here are conditional on the graph and single positions only. Partition words by their three charge counts. There are at most (N+1)² classes. Classes with at most exp(0.56N) words and with u ≥ s/3 therefore have **total** probability at most (N+1)² exp(−0.01N) < exp(−400). The selected class has the fixed-inventory count of the serial experiment. The long-circuit probability and four exponential tails sum to less than 10⁻¹⁰⁰. The [rational check](estimate.py) uses the exact count estimate and positive terms of the logarithm series. No multiplication of marginal detector success rates is involved.

Changing the source correlations can invalidate this result. For example one common random charge copied to all original singles can preserve every one-site marginal but gives a single placement at fixed inventory. This also distinguishes the independent semantic draws from a finite seed ensemble.

## A direct consequence for the proposed vacuum mechanism

If all these distinguishable records count as correctable public information of a **single horizon**, its entropy per owner σ must exceed 0.56 nats. This is incompatible with P★/4 = 0.40774206035. The conclusion does not require identifying the exact maximum over other channels. If instead the same serial information had to fit a horizon of unspecified cell area, the [quarter-area implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L66) would require

    Λ = 3π/(Nσℓ²) < 7.797 × 10⁻⁵³ m⁻²,
    HΛ = c √(π/(Nσ))/ℓ < 47.16 km/s/Mpc.

Here ℓ is the supplied central Planck length. These ceilings are tests of an identification. They are not estimates of the actual vacuum rate. The [opposite test](../quantum_words/SUPPORT.md) required the restricted terminal channel to exhaust the entropy and held these singles fixed. Here the serial channel need only be included in it. Applying both assumptions to the same receiver would be inconsistent.

The [two existing projections of 13 DESI distances](../acoustic_scale/README.md) on flat dust with constant vacuum give lower bounds on HΛ times the acoustic ruler. Dividing by the rate ceiling requires a ruler greater than 172.04 Mpc on the original reduction and 172.53 Mpc on the forest replacement. Both exclude the identification at either supplied length 145 or 147.05 Mpc. As a positive control, at 180 Mpc and matter fraction 0.30 the limiting rate gives χ² = 10.536 and 13.051 against 22.362. Continuity admits rates strictly below that edge too. This control was chosen after inspecting the distance projections. The two reductions overlap. They do not independently measure the ruler or distinguish OPH from a free vacuum amplitude.

A way to test access directly is to ask which of the single-stock readings that a mobile receiver can distinguish are retained after every physically admitted continuation, and which records on the far side of its proposed reception boundary it can never bring back. Showing that the right late channel has the proposed capacity and a proper horizon requires a physical clock, a causal access rule and an area calibration. Neither the commissioned routes nor their exclusion could supply those by assumption.

## How many records would the receiver actually need?

This is a follow-up to the completed full-list comparison. The next bound uses the proposed density only as a threshold for an independently specified instrument. It does not use it to choose a law. Keep the same scan order, stop after r selected singles and retain only the r changes. Use a fixed receiver outside the selected singles with its charge calibrated, as at observer 0 in all three replays. Each query returns one ternary symbol. Let (a,b,c) be the entire inventory. The exact number of readable prefixes is

    M(r) = Σ binom(r,i) binom(r−i,j)
          over 0 ≤ i ≤ a, 0 ≤ j ≤ b, 0 ≤ r−i−j ≤ c.

These are exactly the strings extendible to the given inventory. Choose one completion for each prefix to attain the bound. No different order of r distinct queries can do better under this fixed-count permutation rule. Delays, commands, discarded arms and unseen suffixes carry no message. Count queries, not the total number of physical swaps needed to execute them.

For a region of n owners compare log M(r) to n P★/4, using the displayed decimal P★ exactly for the arithmetic check. The first r reaching that benchmark is **31** on the complete 80-owner sphere, **120** for the 320-owner sphere, and **141** for the 378-owner panel. On the panel the density benchmark refers only to those 378, including the non-singles. The [prefix records](access.json) give the integers on either side. The [replay](access.py) encloses their logarithms by summing the positive odd series after extracting powers of two and bounding the remaining terms by a geometric tail. These are counts for the observed inventories under the selectable permutation policy.

Even in the large component this need not be guessed from small spheres. On the same independent source branch, with an additional failure probability at most 3 exp(−400), every charge occurs at least N/8 times there. Indeed s ≥ 0.651 N and each conditional single probability is at least 1/5, so the same bounded-difference argument gives a tail no greater than exp(−2s(1/5−125/651)²) for each count. Choose a calibrated non-single reader in this component, if one is available. Write

    r₀ = ceil(N P★ / (4 log 3)).

At r₀−1 even unrestricted ternary strings fall short. At r₀ the rational series bounds give r₀ log 3 − N P★/4 > 1/2 and r₀ < 0.372 N. Count ternary prefixes with *uniform counting weight*, unrelated to the physical single probabilities. Each of their symbol counts has mean r₀/3 < 0.124 N. A union bound gives a discarded fraction at most 3 exp(−2(N/8−r₀/3)²/r₀) < 0.1 if we keep only prefixes with all counts ≤ N/8. Every retained prefix is extendible. Since 0.9 exp(1/2) > 1, the first sufficient number of queries is **exactly r₀** for that decimal benchmark, about 0.371143 N. If the benchmark itself shifts, the integer must be recomputed. No physical precision of 123 decimal places is implied.

Thus an observer allowed one fixed sibling reservation and an observer allowed an arbitrarily long series of protected trips face different information limits. The experiment gives no reason for access to stop at r₀. A light crossing time, an e-folding time and the number of retained appointments in an entire causal future are different quantities.
