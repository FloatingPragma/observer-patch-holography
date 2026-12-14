# One more agreed report can change the minimum dimension

**The seven histories alone fit a plane. Add one shared home event and an exact stationary flat representation of this order requires three spatial dimensions.** The result permits arbitrary clock origins and different positive constant tick sizes. It assumes the seven receivers stay at rest in one inertial frame and the representation reflects every causal comparison in both directions. It tests this precise class of effective descriptions. Relative motion, time-varying clock rates, curvature, timing error or restricting the implication to one direction changes the question.

**[How much volume do these four receivers enclose?](../row_26/dimension_volume.md)** Keeping the seven histories, the extra home event and the same clock units, two exact placements give volumes differing by 7.84%. A proposed echo comparison would distinguish them.

[Measured thresholds](ranges.json) · [Record order and acquisition](ranges.md) · [Integer checks](ranges_space.py) · [Tests](ranges_test.py)

## The observation and the comparison

Let C be observer 0 and B be receiver 1565594273. In the [ordered panel](ranges.md#which-records-are-compared), the seven local first receipts of origin 1510014976 have counts

    C      N₁     N₂     N₃     B      B₁     B₂
    9279   9278   9280   9280   7395   7394   7396.

This origin was selected after examining the histories. It adds one home event X. It is not a complete eighth journal. By the [previous-version recursion](ranges.md#the-full-dependency-order-on-seven-histories), X precedes precisely the commits at and after the listed count on each receiver. No commit is an ancestor of X. This uses only the origin and first arrivals. Supplier tie choices and load values are separate comparisons.

Test whether the finite order admits this effective description. Assign receiver i at count n the event (Tᵢ(n), pᵢ), with Tᵢ(n) = τᵢ + hᵢ n, arbitrary real home epochs τᵢ, arbitrary positive hᵢ and fixed positions pᵢ. Choose units with the limiting speed and the tick of C equal to one. Require distinct events to map to distinct spacetime points. For distinct events require precedence **if and only if** the time difference is at least the Euclidean separation, with the later event in the future. Thus incomparable pairs must stay outside each other's cones. Give X any epoch T and position x. These are variables in a representation test. There is no common zero in the acquisition.

Write Dᵢⱼ for the measured threshold at which j first receives i's home report. For a receiver i at threshold D from C, hold its commit n fixed. If the relevant C counts exist, its past includes C(n−D) and its future includes C(n+D). The two intervening counts C(n−D+1) and C(n+D−1) are incomparable with it. Thus with C at the origin and T_C(n) = n,

    D−1 + |Tᵢ(n)−n|  <  ‖pᵢ‖  ≤  D−|Tᵢ(n)−n|.                  (1)

The previous comparison matters. Setting distances equal to thresholds would lose the allowed space between counts.

## Why two spatial dimensions cannot fit the additional event

Only C, B, N₂ and N₃ and the extra home X enter the obstruction. Let L = ‖p_B‖, r = ‖x‖, s = ‖x−p_B‖. Write a = 9279 and b = 7395. The recorded D = D_CB is 3728. Both C counts b±D lie in the prefix. Equation (1) gives D−1 < L ≤ D and |T_B(b)−b| < 1/2. The previous count at C and the first receipt at B give

    T + r > a−1,       T + s ≤ T_B(b).

Thus r−s > a−b−3/2 = 1882.5. Since B's home does not precede X, T−T_B(0) < s. B's home precedes C(D), so T_B(0) ≤ D−L < 1. Adding these bounds yields T < (b+1.5)/2, hence r > 5579 > L. The cosine rule and |r−s| ≤ L give the angle θ between the unit directions e = p_B/L and f = x/r,

    cos θ = (r−s)/L + [L²−(r−s)²]/(2Lr) > 1882.5/3728.

In particular Θ = θ + .001 radians satisfies cos Θ > 1/2, since cosine changes by at most .001 over that increment.

### The two delayed suppliers

Take either N₂ or N₃. Write u for its position, P = ‖u‖, α = a−T_N(a) for its **signed** offset and ρ = √(P²−α²). Its threshold to C is one, its threshold to B is D−1, and it receives X one tick later than C. Put ε_N = |h_N−1|. Equation (1) at a and a±4 implies

    |α| < P ≤ 1−|α|−4ε_N,       ρ² ≤ 1−2|α|−4ε_N.                (2)

For the first bound take the larger absolute offset at the two outer counts. For the second square the first bound and use 4ε_N < 1−2|α|. These local readings are enough to bound the effect of differing rates.

B's commit at a−D+1 = 5552 precedes N(a) and is incomparable with C(a). Thus ‖p_B−u‖ ≤ T_N(a)−T_B(5552) < L−α. At X the preceding count at N gives T + ‖x−u‖ > T_N(a) while T + r ≤ a. Hence ‖x−u‖ > r−α. Squaring these positive bounds gives

    e·u > α + ρ²/(2L)  >  α + ρ²/(2r)  > f·u.                 (3)

In a plane put e at angle zero and f at θ. Equation (3) rules out θ = 0. Write φ for the signed angle of u from e and δ = asin(α/P). We claim

    −π/2 + δ  <  φ  <  −π/2 + δ + Θ.                            (4)

The first projection puts φ between −π/2+δ and π/2−δ. Since cos φ > cos(φ−θ), it also puts φ between θ/2−π and θ/2. Thus ψ = φ−θ+π/2 < π/2. If ψ ≤ δ the claim follows immediately. Otherwise [δ,ψ] lies in [−π/2,π/2]. Integrating cosine above its chord on that interval and applying (3) gives

    (ψ−δ) cos δ / 2 ≤ sin ψ − sin δ < P cos²δ/(2r).

Thus ψ−δ < 1/r < .001, proving (4).

### The two suppliers cannot be far enough apart

Order them by increasing φ. Use u, P, α, ρ, δ for the first, and v, Q, β, σ, η for the second. Let ε be the smaller of their two absolute rate deviations. Their mutual threshold is two. Each one's commits at a±1 are incomparable with the other's at a, so their separation is strictly greater than

    max(h_N₂,h_N₃) + |α−β| ≥ 1−ε + |α−β|.                     (5)

Their angular separation is smaller than Θ+η−δ. If that upper bound reaches π, then η > π/6 and δ < −π/6. Now |α−β| > (P+Q)/2, and (P+Q)/2 ≤ 1−4ε by (2). Even P+Q is too small for (5).

Otherwise the cosine is decreasing up to that upper bound. Expand the cosine of the sum to obtain

    ‖u−v‖² − (α−β)²
      < ρ²+σ² − 2 cos Θ ρσ + 2(1−cos Θ)αβ + 2 sin Θ (ρβ−ασ)
      ≤ 1−4ε + 2|α−β|.

Here the first three terms on the right are at most max(ρ²,σ²) ≤ 1−4ε−2 min(|α|,|β|). For opposite signs the product term is nonpositive and the final term is at most 2|α−β|. For both nonnegative, the last two terms are at most β(α+2ρ) ≤ 2β. For both nonpositive they are at most |α|(|β|+2σ) ≤ 2|α|. This establishes the displayed bound in all cases. Since |α−β| < 1, adding (α−β)² gives at most (1−ε+|α−β|)². This contradicts (5) for every planar placement, home epoch and positive constant rate in this class.

## Exact controls

The following positions are integer witnesses in thousandths of a tick at unit speed. All seven receiver epochs are zero and all seven tick sizes equal one in each example. Only the second example includes X. The coordinates are supplied for this existence proof.

| Receiver | Plane, seven histories only | Three dimensions, also X |
|---|---|---|
| C | (0, 0) | (0, 0, 0) |
| N₁ | (400, 850) | (530, 847, 0) |
| N₂ | (400, −850) | (530, −680, 505) |
| N₃ | (950, 0) | (530, −680, −505) |
| B | (3727100, 0) | (3727270, 0, 0) |
| B₁ | (3726150, 0) | (3726528, 670, 0) |
| B₂ | (3728050, 0) | (3728002, −681, 0) |

In the three-dimensional example take X at (4561776, 4314548, 0) with epoch T = 3000 **ticks**. Integer squared distances check every panel threshold, all seven first arrivals from X and incomparability with all seven homes. No rounding tolerance is used. The [four-commit antichain](ranges.md#what-a-distance-fit-would-have-to-respect) already excludes one spatial dimension without X. Thus one additional origin suffices to change the minimum for this seven-receiver panel.

## A second shared origin rejects that placement

Keep the exact three-dimensional coordinates, receiver epochs and rates above. Permit a new home event Y at any position and any epoch. The [first interval's lower-bound witness](ranges.json), origin 1451491328, reaches N₁ and N₃ at 3424 and N₂ at 3426. This additional comparison was chosen after constructing the placement. Even allowing arbitrary signal emission time, each of the first two stations must be closer to Y than N₂ by **more than one**. The two-count difference and the unreached preceding record imply this strict inequality.

In tick units write q for Y's displacement from N₃ and m = ‖q‖. The displacement from N₂ is q − (0,0,1.01). Its length must exceed m+1, so

    1.01 q_z < .01005 − m.

It is also at most m+1.01. The displacement from N₁ is q + (0,−1.527,−.505), whose length must therefore be less than m+.01. Squaring and substituting the first bound gives

    3.054 q_y > 1.527² + .505² − .01² − .01005 + .98m > 2.576 + .97m.

Consequently q_y > .8 + .31m, so m > .8. The first bound now implies −q_z > .97m. But .31² + .97² > 1. The two components alone would exceed the whole length.

This falsifies the supplied placement on a further reading. The positive construction and the minimum dimension hold for the stated seven histories and X only. A [separate test with two other home reports](ranges_limit.md) rules out every stationary flat placement on its enlarged domain, in any dimension.

Identifying a physical ruler, proper clock rate, light ray or actual stationary frame needs further evidence. No uniqueness of coordinates or dimensional conclusion for general moving or curved descriptions follows.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.slice202.ranges_space
