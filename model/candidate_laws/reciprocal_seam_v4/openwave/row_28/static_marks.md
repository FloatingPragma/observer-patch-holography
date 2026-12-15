# What clock rates would direct travel require on the two marked squares?

**On these two Level 3 trials a static de Sitter patch fails the direct travel test.** Among the three static round vacuum prescriptions below only the negative cosmological term can reproduce all the arrival bins. It requires at least one station clock to run **over 2.747589 times** as fast as a clock at the centre. All four stations can nevertheless have identical rates relative to one another. The centre comparison matters.

[Recorded marks](../row_27/direct_marks.md) · [Numerical checks](test_static_marks.py) · [Comoving comparison](comoving_marks.md) · [Different Level 202 test](optical_patch.md)

## 2a · The timing input

Use the [field receipt](../row_27/direct_marks.json) on release `20261203-electric-seams-v1`, Level 3, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The two groups in cyclic order are (73,148,213,193) and (661,673,706,905). Treat each separately. The signed responses to deliberately sent marks on the registered contacts first exceed .000005 after three continuing records on sides and six on diagonals. The smallest first signal exceeds .0000098. The preceding zero responses and the ±.000001 allowance are from the original follow-up. The four stations were selected for their contact routes.

As in the [launch inequalities](../row_27/direct_marks.md#compare-intervals-without-synchronizing-clocks), suppose each station has any increasing list of boundaries in a common static time, shared over copies. Require launch at the boundary and reception inside the measured bin, including its upper edge. Write s for an optical side length and d for a diagonal. Allow fixed nonnegative delays at each sender and receiver. After averaging the two directions each link gains wᵢ+wⱼ, with wᵢ half the sum of station i's delays. Let U,V be these additions on the two diagonals. Set

    m = min(d₁+U, d₂+V),      u = (U+V)/2,       x = m−u.

Ten alternating side sends from counts 0,3,…,27 and six diagonal sends from 0,5,…,25 bound the same local interval from 0 to 30. Thus every augmented side is strictly below c m for c=3/5. Every side shares an endpoint with each diagonal. If each directed delay including flight can vary by ±ε of its reference, replace c by 3(1+ε)/[5(1−ε)].

By summing opposite routes, 2 max(d₁,d₂) ≤ Σs < 4(cm−u). Hence max(U,V) < (2c−1)m and x is positive.

## 2b · Which sign is possible?

Test stationary observers with radial line element −N² dt² + dr²/N² and angular term r²dΩ², where N²=1−Kr², K=Λ/3. Use unit light speed and the central proper time as t. Divide by N² and set dz=dr/N². Direct unobstructed light takes optical distance in the resulting metric. For K positive the optical radius function r/N is R sinh(z/R), for zero it is z, and for K negative it is R sin(z/R), where R=1/√|K|. Use shortest direct rays in the ordinary simply connected domains.

**Positive or zero K.** In the hyperbolic and flat optical spaces,

    d₁²+d₂² ≤ Σs².

Indeed distance h from a fixed point along a unit geodesic obeys (h²/2)″≥1. In the [hyperbolic cosine rule](optical_patch.md) h″=coth(h/R)(1−h′²)/R and |h′|≤1. The flat limit works too. Integrating on a diagonal bounds twice the squared distance of either other point to its midpoint by the two adjacent squared sides minus half the squared diagonal. Add the two bounds and use the triangle inequality through the midpoint for the other diagonal.

But for y=u/x the marks require

    2x² ≤ d₁²+d₂² ≤ Σs² < 4cm(cm−u)
        = 4c x² (1+y)[c−(1−c)y] ≤ x² c/(1−c).

Even with ε=.05 the last factor is 63/32 < 2. Arbitrary clock gains cannot fix this discrepancy under the direct static assumptions.

**Negative K.** The optical space is an open hemisphere. Measure lengths in units R. A station at polar angle zᵢ has lapse qᵢ=sec zᵢ, with 0≤zᵢ<π/2. For the rest of the test use exact fixed delays, c=.6. We show

    mean(zᵢ) > z★,    sin(.6 z★)/sin z★ = 1/√2,    1.19828524 < z★ < 1.19828525.

Use chords f(t)=2 sin(t/2). Suppose x≤2.4, since a larger x already gives x>2z★. Here u≤x/4. The two diagonals are at least x±(V−U)/2 respectively. The product of their chords is therefore at least f(x)²−u² by the sine product identity. The opposite side sums are each below 2(cm−u). By concavity of log f each opposite chord product is below f(cm−u)². The [Euclidean four-point inequality](../row_27/four_clocks.md) on the chords gives

    f(x)²−u² < 2 f(.6x−.4u)².

Since (f²)′=2 sin t and the interval [.6x−.4u,.6x] lies in [x/2,π/2], twice the decrease from f(.6x)² to f(.6x−.4u)² is at least 1.6ux/π ≥ u². Thus f(x)² < 2 f(.6x)². The ratio increases strictly with x because t cot t decreases, proving x>2z★. Each diagonal is at most the sum of its endpoint radii, so mean(zᵢ) ≥ (d₁+d₂)/4 ≥ x/2.

* By convexity the **mean lapse exceeds sec z★**, hence exceeds 2.747589. At least one clock must exceed this threshold.
* Each true diagonal exceeds 8x/9 since U,V<.2m and u≥max(U,V)/2. At least one station on **each** diagonal must have lapse above 2.06449. Even the other end has angle above 16z★/9−π/2, so **every station exceeds 1.179**. None can itself be the centre.

## 2b · Sharpness and the missing clock

Place all four stations at common polar angle z just above z★, separated by quarter turns on a latitude circle. The diagonals have length 2z and sides s=acos(cos²z). Since sin(s/2)=sin(z)/√2, we have s/3 < 2z/5. Use the midpoint of these two numbers for each coordinate tick, with equal epochs and zero delays. Near z★ the side and diagonal delays in ticks lie strictly between 2 and 3 and between 5 and 6 respectively. This approaches the limiting mean lapse. The test checks all 168 directed bins in each group at z=1.1983 and 1.45, with respective common rates 2.74769 and 8.29856 relative to the centre. Neither predicts any inter-station rate difference.

An independently identified centre and the [two exchanged clock standards](census.md#a-test-on-one-shell) could test the sign. One central comparison bounding any station's proper rate below 1.179 would also exclude this negative branch. These marks supply neither a centre nor that clock comparison. A flat square of side 2.7 with propagation restricted to the perimeter reproduces the same bins. The v4 first responses have actual contact routes. Thus the sign conclusion is conditional on treating the measured arrival as shortest direct light. It gives no measured cosmological term, late observer identification or horizon area.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_static_marks"
~~~
