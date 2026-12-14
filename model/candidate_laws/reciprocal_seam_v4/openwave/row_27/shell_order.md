# Three nearby clocks narrow a distant mass limit

**The largest shell tested on four histories cannot reproduce the order on seven.** The ceiling on total mass length drops from .000097841 to **.000079906** in observer 0's light ticks, under the static hypotheses below. Both zero and a mass length above .000079639 still work. These bounds test one proposed interpretation of the primary records. They give no mass to the subsequent catalogue release.

[Exact bounds](shell_order.py) · [Receipt](shell_order.json) · [Independent replay](test_shell_order.py) · [Four-clock comparison](../row_26/catalogue_clock.md) · [Different exterior source](resolution.md)

## The extra comparisons

Use [the seven histories](../slice202/ranges.md) of Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. A is the issuer of [release/2 entry 18373](https://ldc.floatingpragma.ai/v4/catalogue.html?group=release%2F2&entry=18373#lookup), 1565594273. Its two neighbours are 1565594284 and 1565594275. C is observer 0, offset 1597151118. Add C's three suppliers Nᵢ, offsets 1597151106, 1597151119 and 1597151113.

Between distinct holders the recorded dependency threshold D means that entry n reaches entry n+D and misses n+D−1 wherever both comparisons are covered. Thresholds are reciprocal here. A to C takes D=3728, A to each Nᵢ takes D−1, and C to each Nᵢ takes one. **Every pair of suppliers has threshold two.** They approach A by nearly a full step if the four-clock ceiling is almost reached. The last comparison then leaves too little transverse room to separate them.

Use the [same clock and spatial assumptions](../row_26/catalogue_clock.md#clock-and-spatial-assumptions). These include equal proper intervals at all seven, stationary clocks with unknown epochs, exact optical accessibility for hits and misses, a static spherical source centred on A with at least one enrolled neighbour at or outside its rim, nonnegative enclosed mass, increasing radius, nondecreasing lapse and a vacuum exterior to C. Extend that spherical vacuum **one optical tick beyond C**, or require the same angular lower bound there to exclude shortcuts. We allow arbitrary bearings and radii in the exclusion. No catalogue record establishes these geometric premises.

## Bound without positions

Use C's clock for comparison. Write α for A's tick interval and uᵢ for Nᵢ's. Let T=13952, J=T−D=10224 and ε=1−J(α−1)>0 by the earlier clock test. Denote the optical distances from A by d to C and dᵢ to Nᵢ. Define

    tᵢ = T − time of Nᵢ(T−1),     rᵢ = d−dᵢ,
    sᵢ = distance C to Nᵢ,          sᵢⱼ = distance Nᵢ to Nⱼ.

The thresholds give the following position-free constraints.

* C(T−2) reaches Nᵢ(T−1), which reaches C(T). Hence sᵢ ≤ min(tᵢ,2−tᵢ) ≤ 1.
* A(0) misses C(D−1), while A(J) reaches Nᵢ(T−1). Subtract to get rᵢ > tᵢ−ε. Since rᵢ ≤ sᵢ, the errors δᵢ = tᵢ−rᵢ lie in [0,ε).
* The first and last Nᵢ emissions to C each fit a one-tick strip, giving uᵢ > 1−1/(T−1) > .999. Nᵢ(T−2) misses Nⱼ(T−1), and conversely. Thus sᵢⱼ > min(uᵢ,uⱼ)+|tᵢ−tⱼ|. Since sᵢⱼ ≤ tᵢ+tⱼ, each tᵢ exceeds .4995.

Suppose ε ≤ .1833. Then rᵢ > 0. Every supplier is closer to A than C is, so monotone lapse gives uᵢ ≥ 1. In particular sᵢⱼ > 1+|tᵢ−tⱼ|.

**How little room remains.** Write optical length squared as du²+W(u)²dΩ² with u distance from A. The earlier bound gives d>3727, optical rim ρ<1+1/J and compactness h=2μ/R<.0002, where μ is mass length and R rim areal radius. In the exterior at areal radius b,

    .999 < dW/du = (1−3μ/b)/√(1−2μ/b) ≤ 1.

Hence W(d−1)>3700 and W(d)/W(d−1)<κ=1.0003. Represent the angular offset of Nᵢ from the ray to C by a tangent vector vᵢ on the unit sphere of directions, of length angular separation times W(d−1). A shortest path from C stays within one tick of d. Integrating the radial and angular components gives

    rᵢ² + |vᵢ|² ≤ sᵢ²,      |vᵢ|² ≤ 2δᵢ−δᵢ².

The second inequality uses rᵢ ≥ sᵢ−δᵢ and sᵢ ≤ 1. For a path between suppliers interpolate the optical radii and the tangent vectors linearly. Mapping the latter back to the sphere can only contract lengths since sin θ ≤ θ. Thus

    sᵢⱼ² ≤ (rᵢ−rⱼ)² + κ²|vᵢ−vⱼ|².

Use |rᵢ−rⱼ| ≤ |tᵢ−tⱼ|+|δᵢ−δⱼ| and the strict lower bound on sᵢⱼ. Each pair requires 1 < (δᵢ−δⱼ)²+κ²|vᵢ−vⱼ|². Summing all three and dropping the squared vector sum gives

    3 < Σᵢ<ⱼ(δᵢ−δⱼ)² + 3κ² Σᵢ(2δᵢ−δᵢ²)
      ≤ 9κ² (2ε−ε²) < 3.

The middle expression increases in each δᵢ, since 6κ²(1−ε)>4ε. This contradiction proves α < U = 1+.8167/J. Substituting in the [vacuum bound](../row_26/catalogue_clock.md#clock-and-spatial-assumptions) gives

    h < (U²−1)/(1−U/3727) < .000159811,     μ < .000079906.

It excludes the four-clock h=.000195 shell even if every bearing and epoch is reassigned.

## Can a smaller shell really fit?

Only for this control supply positions. Use a transparent spherical shell with flat interior, optical rim ρ=.99995 and h either 0 or .0001593. Put A at the centre and its two neighbours at opposite rim points, the first on the ray to C. Put C at optical distance 3727.408 and the suppliers at 3726.592. Space their azimuths equally with polar angle arcsin(.5777/3726.592) from C's ray. The [shell construction](../row_26/catalogue_clock.md#how-close-a-nonzero-source-can-come) fixes the exterior radii. With z the interior clock interval, μ = hρ/(2z).

Give C time j, A and the two rim holders time j+(z−1)(j−5119), and each supplier time uᵢj. The radial vacuum formula gives 1 ≤ z ≤ 1.00007966. The suppliers have areal radii above 3700 and differ in radius from C by less than 1. The Schwarzschild lapse ratio therefore gives 1 ≤ uᵢ < 1+10⁻¹⁰.

The calculation brackets optical distances using .99975u ≤ W(u) ≤ u. The ordinary chord bounds them above. For a lower bound contract the polar angle measured from the first endpoint by .99975 and take the resulting planar chord. This projection shortens every path. In particular near- and far-rim lengths from either outer radius differ from the corresponding radial difference and sum by less than .000001. Check both sides of all 42 directed thresholds at both extreme starting indices and both extreme z, allowing for supplier drift. The time differences are affine in each variable separately. The minimum slack exceeds .000048 ticks. An independent check solves for the physical shell radii and enumerates every threshold edge.

Thus these 86,526 events permit flat geometry and a mass length above 99.6% of the new upper limit. Other home reports and other spacetime hypotheses require separate checks. No light signal, rest calibration or source subtraction was supplied by interpreting this order.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.shell_order"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_shell_order"
~~~
