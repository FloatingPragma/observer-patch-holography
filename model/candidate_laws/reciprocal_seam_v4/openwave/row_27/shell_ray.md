# Can the seven clocks and two more reports share the shell's bearings?

**No, if the missing dependencies are exact optical misses.** Two recorded home events force bearings incompatible with the [seven-clock shell comparison](shell_order.md), including its flat control. Allow **one** additional accessible event and both flat and positive-mass examples work. The obstruction concerns the conversion of records to light paths. It neither measures nor excludes gravity.

**[Testing station delays](service_time.md)** allows separate waits before each dispatch. A fifth home tests the particular chart that passes the first four reports.

[Bounds](shell_ray.py) · [Records](shell_ray.json) · [Independent geodesic and timing checks](test_shell_ray.py) · [Earlier expanding](../row_28/expansion.md) and [de Sitter](../row_28/optical_patch.md) tests

## Keep the clocks, add the reports

Use the seven Level 202 histories, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [previously selected two home reports](../row_28/expansion.md#the-observations) arrived at the following local counts. A denotes catalogue issuer 1565594273, called B in that earlier test. C is observer 0. N₁ and N₃ are 1597151106 and 1597151113.

| Report | C | N₁ | N₃ | A |
|---|---:|---:|---:|---:|
| R, 1548243015 | 2939 | 2938 | 2938 | 6665 |
| S, 1451666023 | 2938 | 2937 | 2939 | 6556 |

Keep the [static assumptions and units](shell_order.md#the-extra-comparisons), including radial light from the centre A. Require the smooth transparent spherical optical metric along the additional paths, with no shortcut or obstruction. Write its line element squared as du² + W(u)²dΩ², where u is distance from A. Use W′ ≤ 1 along the rays, allowing piecewise smooth joins with W continuous. This holds for a vacuum exterior and the flat shell interior. More generally W = b N(C)/N at areal radius b with lapse N, so W′ = db/dℓ − b d(ln N)/dℓ ≤ 1 under nonnegative enclosed mass, increasing areal radius and nondecreasing lapse along proper radial distance ℓ. The [clock bound](shell_order.md#bound-without-positions) gives W > 3700 within one optical tick of C. The extension along the new paths matters. We do not assume the locations or emission times of R and S.

## A bearing forced by time comparisons

Let X be either home event with arrival counts a,b at C,A. Let d be the C to A distance and t the event's time in C units. The event is incomparable with C's home. Its first receipt gives a−1 < t+dist(C,X) ≤ a, hence dist(C,X) > (a−1)/2. Further, C(b−1−D) reaches A(b−1), which misses X, where D=3728. Thus t+u(X) > b−1−D+d.

For any point Y within one tick of C put r=dist(Y,X), m=u(Y)+r−u(X). By the triangle inequality

    r > 1467,       0 ≤ m < D+a−b+1+2 = 5 for R, 113 for S.

Consider a shortest optical ray from Y toward X. Measure the outward bearing θ at Y, i.e. the direction back towards the source of a received signal. With w=W(u(Y)), the conserved angular momentum for unit speed is k=w sin θ. The ray must traverse every radius from u(Y) to u(X), a gain of r−m. At radial increment v the angular radius is at most w+v, so even a ray that turns requires

    r ≥ ∫₀^(r−m) [1−k²/(w+v)²]^(−1/2) dv
      = √((w+r−m)²−k²) − w |cos θ|.

Squaring gives 1−|cos θ| ≤ m(1/r+1/w). An initially inward ray must turn within a radial decrease of m/2. At that turn W=k, so w−k ≤ m/2 and |cos θ| ≤ √(m/w), inconsistent with the bound. Thus **cos θ is positive**. This also holds in other azimuths when the shortest ray is not unique.

For h_X(Y)=dist(Y,X) the result bounds the rates of change of h_X plus a radial term,

    |∇h_R + ∇u| < .098,       |∇h_S + .892 ∇u| < .453.

Indeed the squared expression with coefficient λ is 1+λ²−2λ cos θ. Integrate along either supplier baseline from C. Equivalently use the first variation of distance along the path, almost everywhere, since every minimizing direction satisfies the bound.

## One contradiction at local count 2938

Let n=2938. Write the times of N₁(n−1) and N₃(n) as n−1+α and n+β. Let their distances to C be P,Q, both at most one. The one-count comparisons imply α ≤ 1−P and β ≥ Q−1. Write rᵢ=d−u(Nᵢ).

* N₁(n−1) reaches A(n−1+D−1), while C(n−1) misses that entry. Hence r₁ > α.
* R reaches N₃(n) but misses C(n). Thus h_R(N₃)−h_R(C) < β, so r₃ < β+.098Q.
* S reaches N₁(n−1) but misses **the very same N₃(n)**. Hence

      1+β−α < h_S(N₃)−h_S(N₁)
              ≤ .892(r₃−r₁)+.453(P+Q).

Combining requires 1 < .108(2−P−Q)+.892·.098Q+.453(P+Q) ≤ **.993416**. The observations fail this necessary bearing test even before one asks for a particular mass.

**One-miss control.** Keep every reported count but allow S to be accessible at N₃(2938). Use the [supplied control positions](../row_28/expansion.py) as optical polar vectors from A, with all homes simultaneous. The rim is at optical radius .998. The choices h=2μ/R between 0 and 5×10⁻⁸ inclusive fit this modified order. The Euclidean chords have more than .0015 tick margin at all thresholds. The shell satisfies (1−3h/2)u ≤ W(u) ≤ u, so distances change by at most 12000h on chords below 8000. Every station lies at or inside C's radius, so clock offsets are between 0 and 13952h. Their sum with the travel allowance is below .0015. The independent test enumerates the shifted thresholds. No home report was changed.

## A matched ray if only the seven clocks are used

The seven-clock examples alone make a separate, falsifiable prediction. Use the [specified flat and h=.0001593 shell positions](shell_order.md#can-a-smaller-shell-really-fit). In a prospective optical survey the nearer rim observer H (1565594284) sends two identified pulses one proper interval apart on the direct outward ray to N₁. N₁ records the arrival interval and the outgoing direction of travel there. Survey the angular separation Φ independently and form the [bend](exterior.md#the-records) Φ+θ_N−θ_H using angles to the outward radial direction.

| Supplied geometry | Interval ratio N₁/H | Bend, radians |
|---|---:|---:|
| Flat | 1 | 0 |
| Positive shell | 1.00007963 to 1.00007965 | 1.235×10⁻⁸ to 1.237×10⁻⁸ |

Here sin Φ=.5777/3726.592. Write x=R/b_N for rim to receiver areal radius ratio. The construction gives 1/3800 < x < 1/3700. The interval ratio is √[(1−hx)/(1−h)]. For y=R/b and t=sin θ_H, angular momentum gives

    Φ = ∫ₓ¹ t [1−h−t²y²(1−hy)]^(−1/2) dy.

This increases from zero, so the specified small angle has a unique outward solution with t ≤ Φ/(1−x) < .0002. It is shortest. For paths with W ≥ k, integrate the unit covector √(1−k²/W²) du + k dφ using angular distance φ from the starting direction. This lower bound is attained on the ray. Reaching W < k inside the rim would cost more radial distance alone than a rim arc followed by a radial trip.

The bend is the integral of 1−W′ over angular travel. Since W′=(1−3hy/2)/√(1−hy), the integrand lies between hy and 1.001hy. The angular weight in y increases and its maximum to minimum ratio is below 1.000001. Thus its weighted mean y lies between (1+x)/2 and 1.000001 times that value. The tests also solve the radial and ray equations directly. The chart and receiver positions are supplied for this comparison. The original arrivals contain no such angular survey, and the two additional reports show exactly where extending this geometric interpretation can fail.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.shell_ray"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_shell_ray"
~~~
