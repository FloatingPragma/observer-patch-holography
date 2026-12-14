# How much gravitating mass could the catalogue clocks hide?

**One catalogue release has three holders on the seven recorded histories.** Including observer 0, their 44,670 records permit zero mass and a mass length above .0000974807 in central light ticks. Under the static interpretation below they exclude .000097841 or more. The nearly matching upper and lower examples concern the **total** mass of a hypothetical source. They give no positive lower bound and no identification of an excitation at rest.

[Exact ceilings](catalogue_clock.py) · [Catalogue join](catalogue_clock.json) · [Controls](test_catalogue_clock.py) · [From active mass to rest mass](weigh.md)

## What a single central date supplies

Use the [Level 202 primary](../slice202/ranges.md), radius T = 13952, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. C is observer 0 at native offset 1597151118. Each observer starts its own count at home. Match one [catalogue issuer](../rest_reference/eligible.md) A by address. C first receives A's **initial** report at D. No arrival date means no bound here.

Under the [registered previous-version rule](../../SPEC.md#protected-records), D equals the shortest enrolled distance by the [first-receipt theorem](../../../../../Lean/Geometry/ObserverReceiptShells.lean). Set J = T−D. The following comparisons use the dependency of a record on every consulted input. They include paths that lose a supplier tie.

* C has a confirmed origin Y at distance T and first halo at T+1. From any site at distance k from C, every path through T−k steps stays certified. Y is at least T−k steps away. Hence every local version through T−k is productive, by taking prefixes of a shortest path to Y.
* For 0 ≤ j ≤ J, A(j) precedes C(j+D). Backtrack the previous versions along a shortest path to A. Every required version exists by the first point. It misses C(j+D−1) since each step decreases the index at least once and crosses at most one link. Also C(0) misses A(j) for j < D.
* For any enrolled neighbour X, A(0) precedes X(1) and X(0) precedes A(1). Both first entries exist.

This derives a piece of A's history from the certified central cone. It does not require a stored second emission or a full remote journal. These comparisons predate any [fresh isolated release](../rest_reference/energy_index.md). They provide no date of a subsequent strict write.

## Clock and spatial assumptions

Test one origin at a time. Require stationary observers with one **equal local proper unit** per entry, as in the [c6 comparison](../row_27/common_time.md), and exact optical accessibility for the listed hits **and misses**. Measure time in central ticks with light speed one. In a static reconstruction C counts at times n, A at β + αj with unknown epoch β. The ratio α = N(C)/N(A) uses the static lapse N. Write d for the optical distance from A to C.

For every j from 0 to J the threshold gives

    D−1 < d + β + (α−1)j ≤ D.

Thus α < U = 1 + 1/J for J > 0. At m = min(J,D−1), C(0) misses A(m), so β+αm < d. Combining with the other miss,

    d > d₀ = (D−1+m)/2.

No synchronization was used. The receiver need not have observed any changed load from A. If the absent dependencies say nothing about possible signals, both estimates lose their basis.

**Additional spatial calibration.** Suppose A is at the centre of a static spherical source and one enrolled neighbour X is on or beyond its rim. C is outside. Require increasing areal radius, nonnegative enclosed geometric mass, a positive nondecreasing lapse and no faster route than radial light from the centre. From the rim to C assume the [vacuum exterior](../row_27/exterior.md) with zero vacuum offset, total mass length μ ≥ 0 and f(r) = 1−2μ/r > 0. These are trial hypotheses about the same records. They do not follow from the contact graph.

Let R be the rim area radius, h = 2μ/R, x = r_C/R > 1, z = N(C)/N(R) between 1 and α, and ρ the centre-to-rim optical distance in C units. The two reciprocal first contacts give d_AX ≤ (α + N(C)/N(X))/2 ≤ α. Under the spatial assumptions dℓ ≥ dr for proper radial distance and dt = N(C) dℓ/N(r) on a radial ray. Consequently

    R z ≤ ρ ≤ d_AX ≤ α < U.

The vacuum part of the ray has length L = d−ρ. Since f rises outward,

    z²−1 = h (1−1/x)/(1−h),
    L = √f(r_C) ∫_R^{r_C} dr/f(r) ≤ R z (x−1)/√(1−h) ≤ ρ (x−1)/√(1−h).

Therefore (1−h) x/(x−1) ≤ 1 + ρ/L = d/L. For 4 ≤ D < T we have d₀ > U. This gives the two open ceilings

    F = (U²−1)/(1−U/d₀),
    h < min(1,F),                 μ < min(U,F)/2.

For the second, multiply h ≤ (z²−1)d/L by R ≤ ρ/z and use ρ < U, z ≤ U and monotonicity of z−1/z. Also 2μ < R < U. The length unit for μ is light travel in one central proper tick. No radial ratio, count-to-radius equality or physical gravitational coupling was fitted.

## Coverage and limits

The [addressed overlay](../rest_reference/energy_index.md) has 164,592 candidate release issuers on six panels. Observer 0 never heard 4,035 within the prefix. Another 23 were heard on the last count, leaving no interval. For **160,534** the formula applies conditionally. For 138,431 of those the ceiling is below .001 and for 12,928 below .0001. These are separate hypotheses centred at each address. They cannot be combined as a single field of isolated spherical sources.

| Catalogue group, entry | Issuer offset | D | J | Upper μ, rounded up |
|---|---:|---:|---:|---:|
| release/0, 4967 | 1442341204 | 6785 | 7167 | .000139559 |
| release/0, 14437 | 1597154774 | 123 | 13829 | .000072913 |
| release/2, 18373 | 1565594273 | 3728 | 10224 | .000097841 |

The second gives the smallest upper bound in this scan. Earlier receipt buys a longer interval but also weakens the separation test. These are timing limits. The differences cannot rank the excitations by mass.

## How close a nonzero source can come

The last issuer is receiver B of the [seven histories](../row_27/threshold_clock.md). Its strict partner 1565594284 and booked neighbour 1565594275 are also on the panel. They arrive at C one count earlier and later. Use only the four histories of C and these three holders. The [test](test_catalogue_clock.py) checks both edges of all twelve directed thresholds over their full observed lengths.

Supply a transparent static thin shell with flat interior and constant interior lapse. Put A at the centre, its two neighbours on opposite points of the shell, C beyond the nearer point. Use either h = 0 or h = .000195. Prescribe ρ = .9999 and d = 3727.5. Choose x > 1 from

    d−ρ = ρ √(1−h) [x−1 + h ln((x−h)/(1−h))].

The right side increases continuously from zero without bound. Set R = ρ/z. The three inner clocks all have 1 ≤ z ≤ 1/√(1−h) < 1.00009752. Give them times j + (z−1)(j−5119) and C times j. No shift exceeds .499205 ticks. For h positive, μ = hρ/(2z) exceeds .0000974807, more than 99.6% of the proven ceiling.

The radial distances are exact. To bound any shortcut between opposite rays, let u be optical radial distance and W the optical circumference radius. Inside W=u. Outside W = r√(f(r_C)/f(r)) and dW/du = (1−3μ/r)/√f(r) > .999. Thus W ≥ .999u throughout. Measure polar angle θ from the first endpoint's ray. Every path is at least as long as its planar projection with radius u and angle .999θ. Between opposite directions ending at ρ its length is at least the sum of radial distances minus ρ(1−cos(.001π)) > the sum minus .000008. The route through A supplies the upper bound. These margins suffice even for the far neighbour. This construction matches the restricted order, with no claim about the rest of the sphere or evidence for an actual shell.

A different clock gain, moving source, variable forwarding or an uncalibrated size changes the inference. A source much larger than one optical tick need not obey this length ceiling. Electric fields outside the putative rim require their own stress correction. Treating the primary history as the gravity of a later prepared release would also require an independent correspondence. Even a measured static mass length would need a matched blank, support and binding controls, rest comparison and calibrated coupling to give a particle rest energy. No such subtraction enters here.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.catalogue_clock"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_catalogue_clock"
~~~
