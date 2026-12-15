# Would the collision measure a mirror pair of areas?

**If the collision phase came from a spatially uniform quartic coupling in the scalar tube, every mirror pair of areas would have zero first variation in its geometric mean at fixed volume around the uniform reference.** The pressure test changes at first order there. This rules out a joint identification of that contact with this geometric coupling and of a mirror pair with a contracting boundary in this model.

[Collision reading](collision_phase.md) · [Spatial operator](../row_26/pair_ruler.md) · [Static tube](../row_26/pair_area.md) · [Optical ambiguity](pair_shape.md) · [Derivative checks](test_collision_phase.py)

## 2a · Keep two measurements distinct

Use the same Level 4 six holders and prepared controls as in the [live collision comparison](collision_phase.md). The one-marker transfer fixes a quadratic wave action up to its common factor. The two-marker comparison detects an extra phase χ = π/2 at every contact relative to an antisymmetric product of the measured single-marker evolution. The local phase is independent of the preparation whenever the two fringes are visible. Hold the branch of χ fixed in a continuous variation. A local logarithm has a 2π ambiguity beyond that branch.

## 2b · Supply a possible physical interpretation

Use the static tube with proper cross section Aᵢ, lapse Nᵢ, proper length Lᵢ and the same positive coefficient μ in the scalar potential. Let zᵢ = rᵢ φᵢ relate the measured marker field to the proposed geometric scalar, with rᵢ positive. Set g = 1/√2, v = 2(1−g), D the ordinary path Laplacian. The [single-wave calculation](../row_26/pair_area.md) gives

    Aᵢ Lᵢ/Nᵢ = rᵢ²,         μ² Nᵢ² = v + g (Dr)ᵢ/rᵢ,
    Aᵢ = √g rᵢ² t^(σᵢ/2),    Lᵢ = Nᵢ /(√g t^(σᵢ/2)).

Here σᵢ alternates +1,−1 from 288 and t>0 is free. Volume is V = Σ rᵢ² Nᵢ.

**Additional hypothesis to test.** Suppose the interaction in action units is a common λ>0 times |φᵢ|² |φⱼ|², integrated with the geometric mean of the two local four-volumes A L N on an active link. Identify the two measured occupation factors with the normalized intensities |z|² for the coefficient of the two-marker term. This would require

    χᵢⱼ = λ √[(A L N)ᵢ (A L N)ⱼ] / (rᵢ² rⱼ²)
         = λ (Nᵢ/rᵢ)(Nⱼ/rⱼ).

This is an extra spatial discretization, operator identification and field normalization. The microscopic contact fixes its own dimensionless phase. The quadratic recurrence does not imply this interpretation.

## A direct inverse for first variations

Start at uniform r and hence uniform N. Allow arbitrary differentiable changes, even asymmetric ones. Fix V and μ. Write x = δ ln r and n = δ ln N. Then

    n = a D x,     a = g/(2v),
    Σ xᵢ = 0,      y = n−x,      Σ yᵢ = 0,
    dᵢ = δ ln χᵢ,ᵢ₊₁ = c + yᵢ + yᵢ₊₁,     c = δ ln λ.

The first equality uses Dr=0 at the reference. The volume equation gives 2Σx + Σn = 0. Even a change of λ common to all sites can be left unknown.

Average each holder with its reflected partner and write the resulting three numbers from outside to inside with a bar. Define u=(d₀+d₄)/2, w=(d₁+d₃)/2 and z=d₂. Then u=c−ȳ₂, w=c−ȳ₀ and z=c+2ȳ₂. Invert them,

    c = (2u+z)/3,       ȳ = (c−w, w+u−2c, c−u).
    ȳ = (a D₃−I) x̄,     D₃ = [[1,−1,0],[−1,2,−1],[0,−1,1]].

Reflection commutes with D. The eigenvalues of D₃ are 0,1,3 and none gives a zero eigenvalue of a D₃−I. Hence the data fix x̄. Each mirror pair has opposite signs σ, so the log change of its geometric mean area equals 2x̄, including when t changes. At a reference with t=1 the log change of its area **sum** is also 2x̄. At other values of t this last statement need not hold.

**Precision and counterexample.** Applying the three-by-three inverse, absolute errors bounded by ε on each input log slope give errors below 4.223ε on the outer log area slope and 7.512ε throughout. These bounds assume the geometric identification and a slope estimate. An error on a finite phase reading alone is insufficient to bound a derivative. The [test](test_collision_phase.py) varies all six site gains, volume-normalizes the finite perturbed tube, changes t and λ and compares central differences with the inverse. An antisymmetric x solving (a D−I)x=σ has x₀≈1.478. At c=0 every dᵢ vanishes while one end grows and the other shrinks. Inferring an individual end area would fail.

## What this decides for two overlapping regions

A single triple requires care. The end holders of 123 are **both odd indices**. Varying just t multiplies their area sum by 1/√t relative to t=1 without changing any clock, site volume or interaction phase. Nor does a constant whole volume imply constant volume on the triple.

Instead compare **123 and 234 together**. Use the [outer change](../row_26/joint_regions.md) with amplitude ε of either sign. Each triple gains ε/12 in its sum C of odd probabilities. Only the outer pair in each triple changes, so each measured entropy slope is β/12=(ln 2)/18. The [endpoint comparison](../row_26/rim_information.md) has the correct compensating information slope on both.

Test a physical interpretation starting at uniform r and t=1. Take the sum of the three local volumes as each region's volume. Try the sum of its two end cross sections as its boundary area. Require constant μ, λ, a differentiable family and the observed fixed phases. Do **not** assume fixed volume. Without fixing V we have

    δ ln V = Σ xᵢ/3 = c − (d₀+d₂+d₄)/3.

This follows from Σ nᵢ=0 and the three disjoint links. Thus even if V is allowed to vary, its first variation vanishes for c=d=0. The inverse above applies. Each reflected pair has opposite x, hence also opposite n. Site log volume slopes 2x+n and log area slopes 2x+σ δln(t)/2 are both antisymmetric. The two triples therefore have cancelling volume slopes, and their proposed boundaries have cancelling area slopes.

Suppose both regions saturate the [regional ceiling](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1026-L1041) H+η A ≤ C₀(V) at the reference with common η, common differentiable C₀ and the same positive change admitted. Add the two right derivative inequalities. They require

    (ln 2)/9 + η (A′₁₂₃+A′₂₃₄) ≤ C₀′(V₀) (V′₁₂₃+V′₂₃₄) = 0.

The proposed area term vanishes. At least one region misses the required inequality by **(ln 2)/18 nats per unit amplitude or more**. This adds two inequalities on overlapping regions. It requires no additivity of their entropies. The argument uses the ceiling at varying volumes. The fixed-volume stationarity theorem alone would require both volumes to be held fixed. If λ can change freely then even rescaling every r by a common factor and λ by its square preserves all phases and changes V.

**A test for a separate reconstruction of space.** Freeze the measurement of geometry on other records. Identify which regions, if any, the two triples describe. Measure the two volume and area changes including any transverse distances, without fitting a ruler to entropy. At fixed volumes and a separately known η the signed sum of the two area slopes would have to be −ln(2)/(9η) under two-sided saturation. A geometry with no identified regions makes no prediction for this comparison. The result excludes the joint scalar tube interpretation above. It supplies neither a physical ball nor a value of Newton's constant.
