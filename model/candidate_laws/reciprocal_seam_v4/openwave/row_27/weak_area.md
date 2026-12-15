# How closely do two rounds of causal contacts constrain area?

**At 2²⁰ bins of separation, the conditional bound on the absolute log change of an adjacent geometric mean of areas is .002194. With mirror-symmetric lapses it tightens to .00005603.** This requires stable proper ticks and the same specified tube model at fixed volume and mass coefficient. Bilateral messages alone leave either sign of area change possible.

[Clock experiment](weak_clock.md) · [Calculations](weak_clock.json) · [Independent tests](test_weak_area.py) · [Tube assumptions](../row_26/pair_area.md) · [Metric work control](../row_26/work_metric.md)

## 2b · Which comparisons are needed?

Compare a reference and a changed preparation on 288–291–290–481–483–480, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the [weak messages](weak_clock.md) on each neighbouring pair twice, D continuing records apart, with D even. The two visits to a particular edge must use the same local bin convention, including waits. Require causal influence in each direction **within** each pair of bins, a static reconstruction for each preparation and uninterrupted stationary bin lengths. A statistical contrast must certify these causal windows on that reconstruction. A mixture with an unknown timing law need not do so.

Let u and v be two neighbouring bin lengths in the reconstructed time. The first pair of bins must overlap, as must the second. With arbitrary relative start e,

    −v ≤ e ≤ u,      −v ≤ e+D(v−u) ≤ u.
    D |v−u| ≤ u+v,     1/R ≤ v/u ≤ R,     R=(D+1)/(D−1).

This [clock inequality](score_clock_link.md#2b--what-timing-follows-for-the-shared-history) needs no one-way flight time or common epoch. It concerns assigned intervals. To use it for proper geometry assume bin length τᵢ/Nᵢ with positive lapse Nᵢ and proper duration τᵢ. Assume each holder's |Δ ln τᵢ| ≤ d across the two preparations. The holders need not have equal proper durations. Write osc for maximum minus minimum, q=Δ ln N and n=6. Taking differences of the two log rate bounds, summing along the path and allowing drift only at its endpoints gives

    osc q ≤ B = 2(n−1) ln R + 2d.

If **both** lapse profiles are mirror symmetric, use the first three sites and n=3. Symmetry of the wiring or of the message probabilities would not suffice.

## What a second standard would fix

Only the **spread** of the clock drift enters B. Write δᵢ=Δ ln τᵢ. In the sum along a path the intermediate δ terms cancel. Thus 2d may be replaced by osc δ. In the mirror comparison only the first three holders are needed since they contain all distinct lapse values.

On each preparation, suppose an independent device registers positive unwrapped phase per count Fᵢ=gᵢ ω τᵢ. The local gains gᵢ must be stable across the change. The proper frequency ω must be common across the sites within each preparation. Form

    Jᵢ=ln[(F′ᵢ/F′₀)/(Fᵢ/F₀)]=δᵢ−δ₀.

Use holder 288 as reference 0. Five such ratios, or two with proved mirror lapses, suffice. Even a change of the common frequency cancels. If each log reading has error at most ε, use osc J + 4ε for the drift budget. In a difference of two J values the reference cancels before bounding four errors. This bound also handles the reference itself. A clock reading preset per visit would always give J=0 even when local proper durations changed. Unknown site-dependent frequency shifts can hide any such change. The [controls](test_weak_area.py) illustrate both cases on synthetic profiles. No independent proper standard is identified in the colour data.

### Do the existing colour clocks supply this reading?

The [shared beat](../row_26/pair_beat.md) on five holders would give Ωτᵢ/Nᵢ per count if it tracks one common coordinate phase. Multiplying τᵢ and Nᵢ by the same local factor leaves that reading unchanged. More shared lines can check phase winding while retaining this ambiguity.

On the actual six-holder comparison, stop fresh copies **before any weak apparatus**. Each holder gets each of the three colours with probability 1/3 in every local basis on every arm, at every unprobed stop. Indeed the reference is I/729. Each [marker change](../row_26/six_radii.md) has zero diagonal and is preserved by either free visit. Any two different marker positions differ at two sites, so tracing out all but one kills every cross term. The local colour marginal stays I/3, whose modular flow is trivial.

The [pair clock](../row_26/local_gain.md) also fails at this reference. Each pair has I/9 and odd probability p=1/3. Its modular gap ln[(1−p)/(2p)] is zero, so no finite modular step on that pair implements the measured π/2 relative exchange phase. Yet the joint comparison still resolves a source. At t=1/128 the odd probability on 290–481 changes by +1/768 on inner and −1/768 on even inner. The other four adjacent rates stay fixed on those arms. This obstruction concerns modular flow from the indicated colour marginals. It leaves open a prepared local oscillator, other clock algebras and histories conditioned on actual measurements.

## From clock rates to field gains

Require the [static tube equations](../row_26/pair_area.md) in both comparisons with unchanged spatial operator and units. Let r be its positive field gains, g=1/√2, L the path Laplacian with a single edge at each end, μ the common positive mass coefficient and V the proper tube volume.

    H r = μ² diag(N²) r,     H=2(1−g)I + g L,     V=Σᵢ Nᵢrᵢ².

At mirror-symmetric lapse, uniqueness of the positive solution up to scale forces mirror-symmetric r. Folding the central edge drops its zero difference and leaves exactly H on three sites. Volume in the fold carries the same factor two in each comparison.

**A finite stability estimate.** Put G=H⁻¹ and C²=max GᵢₖGⱼₗ/(GᵢₗGⱼₖ) over all indices. Up to one positive scalar,

    Gᵢⱼ = u_min(i,j) u_(n−1−max(i,j)),       i,j starting at zero,
    u₀=1,     u₁=2√2−1,     uₘ₊₁=2√2 uₘ−uₘ₋₁.

Multiplication by H/g gives the identity times (2√2−1)uₙ₋₁−uₙ₋₂. This sequence is positive and increasing. For i<j the row ratio Gᵢₖ/Gⱼₖ is constant outside [i,j] and decreases across it. The largest ratio of maximum to minimum occurs for the two end rows, at the end columns. Thus C=uₙ₋₁, equal to **70√2−41** on six sites or **7−2√2** on three.

For F(x)=ln(G exp x), each derivative row is a probability distribution proportional to Gᵢₖ exp xₖ. For two rows p,s, the ratios pₖ/sₖ span at most a factor C². If their extremes are a≤1≤b, convexity bounds the s-average of (pₖ/sₖ−1)₊ by (1−a)(b−1)/(b−a), zero for identical rows. This total variation is at most (C−1)/(C+1), by maximizing at b=C²a and a=1/C. Apply the derivative to any vector and integrate along a straight line. Hence

    osc(F(x)−F(y)) ≤ [(C−1)/(C+1)] osc(x−y).

Put h=Δ ln r. The tube equation gives ln r=2 ln μ+F(2 ln N+ln r). Applying the bound and bringing the h term to the left yields **osc h ≤ (C−1) osc q**.

## Fixing the common factor

Cross-multiply the two equations for r and r′. Symmetry of H implies Σᵢ rᵢr′ᵢ(N′ᵢ²−Nᵢ²)=0. Thus min q ≤ 0 ≤ max q. Equal volumes imply a positive weighted mean of exp(qᵢ+2hᵢ) is one, with weights proportional to Nᵢrᵢ². Consequently min 2h ≤ max |q| and max 2h ≥ −max |q|. Combining both bounds gives

    |2hᵢ| ≤ max |q| + 2 osc h ≤ (2C−1) B.

If volume and mass coefficient change by known amounts, add |Δ ln V|+|Δ ln μ| to the last budget. The cross-product now brackets zero for q+Δ ln μ, and the weighted mean is V′/V.

The site area is √g rᵢ² t^(σᵢ/2) for alternating σ=+1,−1 and a free common t>0. The bound applies to each area when t is unchanged. Even if t changes it applies to **√(Aᵢ Aᵢ₊₁)** since the alternating terms cancel. With mirror lapses and equal end areas in each comparison, t=1. Equal end areas alone give the weaker site bound (3C−2)B at fixed V,μ, since Δ ln t / 2 equals h_last−h_first.

| D | Six-site log area bound | Mirror log area bound |
|---:|---:|---:|
| 4096 | .561475 | .014343 |
| 65536 | .035093 | .00089639 |
| 1048576 | .002194 | .00005603 |

These are rounded up with d=0. At D=2²⁰, d=.00001 raises the bounds to .004494 and .00020289. The table evaluates a formula for alternative separations. Only the last spacing also appears in the long source calculation.

## Controls and scope

The [two example tubes](../row_26/pair_area.md#either-sign-at-the-same-volume) shift end area to 1.066719 or .933891 of reference with lapse log spreads .128988 and .116382. Even the six-site B at D=4096 and d=0 is below .004883, excluding both from a flat reference under these conditions. If the proper ticks scale with the lapses, every assigned bin can stay identical. Independently, changing t from 1 to 1.44 raises one end area by 20% with unchanged clocks and neighbour products.

The proof bounds a geometric interpretation of the wave coefficients. The same scalar model [fails the local work test](../row_26/work_metric.md). Neither static tube validity under the interventions, stable proper ticks, fixed volume nor identification with the area of a surveyed sphere follows from the weak messages. The bound supplies no sign or gravitational coupling.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_weak_area"
~~~
