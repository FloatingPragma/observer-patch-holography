# How many extra causal relations does a flat description need?

**Exactly one in three or more spatial dimensions, exactly two in a plane.** Keep the seven receiver histories and the two external home events [R and S](ranges_limit.md). Require every actual dependency to be causal in the description. Permit its cones to contain extra pairs whose records have no such dependency. This changes one premise of the previous test. It leaves the records intact.

[Exact comparison](ranges_relax.json) · [Integer coordinates](ranges_relax.py) · [Independent tests](ranges_relax_test.py) · [Input receipts](ranges_limit.json)

## Which report can distinguish the descriptions?

The set has 86,528 events, including R and S, and 3,743,504,128 unordered pairs. Of these, 2,910,743,162 are comparable by the journal protocol. Count one error whenever the proposed ordering makes an incomparable pair comparable. Omitting or reversing any required dependency disqualifies a description. As in the [exact comparison](ranges_space.md), require an injective placement, a flat causal cone with unit limiting speed and stationary receivers with positive affine clocks. Epochs and rates can differ. Origins R and S each contribute a single home event with free position and epoch.

| Supplied placement | Origin | Receiver | First count inside the cone | Actual first receipt |
|---|---|---|---:|---:|
| Two spatial dimensions | R, 1444937728 | Observer 0 | 5474 | 5475 |
| Two spatial dimensions | R | 1597151119, N₂ | 5475 | 5476 |
| Three spatial dimensions | S, 1451623809 | 1597151113, N₃ | 2635 | 2636 |

The table lists **all** extra relations in the two examples. The changing winners inside a tie play no role in this comparison. Both use equal tick sizes and zero epochs. Every other comparison, including the full seven-history order and the incomparability of R and S, is exact. For two fixed positions, the first count difference inside a cone is the ceiling of their separation in tick units. The integer checks in the [reader](ranges_relax.py) therefore cover the full prefixes. These constructed positions are mathematical witnesses. The records supply neither the positions nor a common epoch.

The distinction is testable. If the chart predicts only when communication is possible, it can admit a causal possibility without an actual dependency. If the chart instead predicts first arrival exactly, a single comparison rejects the displayed three-dimensional placement. N₃ **lacks** the designated report S at count 2635. Counting agreements alone would obscure the decisive observation.

## Why no placement can improve the counts

The [two-origin obstruction](ranges_limit.md) rules out zero extra relations in any dimension. Appending zero coordinates to the three-dimensional example gives the upper bound in all higher dimensions. It remains to exclude a plane with just one extra relation. We allow that relation anywhere, even between panel commits.

**Interior comparisons survive.** Take two different receivers at counts i and j and shift both counts by the same integer k. Whether the first commit precedes the second in the chart depends on whether an affine time difference meets a fixed distance. If it does at k = 0, it does at k = −1 or k = 1, provided those counts exist. The actual dependency test depends only on the count difference. An extra relation at an interior pair would therefore cost at least two. Every interior receiver comparison is exact at a budget of one.

### The report R confines two suppliers to a narrow angle

Let C denote observer 0 and use the notation of the [two-origin proof](ranges_limit.md#direction-bounds-from-the-two-reports). Write a = 5475, n = a−1, b = 9201, D = 3728. R precedes N₁(n) and N₃(n). The following three absent dependencies must remain absent.

* C(1) cannot precede R, since C(0) would also precede R.
* R cannot precede C(n), since C(n) precedes N₂(n+1) and N₂ first receives R at n+2.
* R cannot precede B(b−2), since it would also precede B(b−1).

Each violation would cost two extra relations. Set C at the origin, with its count as its time. Denote B's position by L e, R's epoch by T and its position by r f, where e and f are unit directions. Put s = ‖r f−L e‖. The first two absences imply T < 1+r and T+r > n, hence r > (n−1)/2. At B(b−2) the C counts b−2±D and the intervening counts are interior. Thus D−1 < L ≤ D and T_B(b−2) ≥ b−2−(D−L). The third absence gives T+s > T_B(b−2), while R precedes C(a), so T+r ≤ a. Consequently

    0 ≤ L−(s−r) < D+2−(b−a) = 4,
    ‖e+f‖² < 8 [1/(D−1) + 2/(n−1)] < .08².

Orient the plane so e is at angle zero and −f is at a nonnegative angle θ ≤ π. In particular cos θ > 1/2.

### Their mutual separation is impossible in a plane

For either N₁ or N₃ write u for its position, P for its length, α = T_N(n)−n for the signed offset and ε_N for the absolute rate deviation from one. Using C's adjacent counts at n and n±4 gives

    |α| < P ≤ 1−|α|−4ε_N,      ρ² = P²−α² ≤ 1−2|α|−4ε_N.

These are [the local clock bounds](ranges_space.md#the-two-delayed-suppliers), with the opposite offset convention. Since N(n) precedes B(b) while C(n) is incomparable with B(b), L−‖L e−u‖ > α. Since R precedes N(n) but cannot precede C(n), ‖r f−u‖ < r+α. Squaring these positive inequalities gives

    e·u > α,       (−f)·u < α.

Thus θ > 0. Write φ for the signed angle of u and δ = asin(α/P). The first projection puts φ between −π/2+δ and π/2−δ. The second requires φ < −π/2+δ+θ. Indeed cos φ > cos(φ−θ) implies θ/2−π < φ < θ/2. On that side of the axis cos(φ−θ) < sin δ forces φ−θ < −π/2+δ. Both directions therefore satisfy

    −π/2+δ < φ < −π/2+δ+θ.

The two suppliers have mutual threshold two. Their comparisons at n and n±1 are interior and exact. These are precisely the hypotheses of the [separation inequality](ranges_space.md#the-two-suppliers-cannot-be-far-enough-apart), with θ replacing Θ. The sign convention is immaterial there since the argument treats signed offsets and the mutual lower bound uses the absolute offset difference. It follows that their planar separation is too small. This excludes one extra relation in a plane, proving the claimed minimum.

## Scope

This is a finite minimum for the specified receiver commits plus R and S. The [other extra home](ranges_space.md) is a separate comparison. The placements need not extend to additional reports. The result distinguishes exact order from order preservation without converting a dependency into a measured light ray or a coordinate into an observed position. The placements were constructed after inspecting the readings.

    m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
    .venv/bin/python -B -W error -m "$m.ranges_relax"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.ranges_relax_test"
