# How many directions must a spherical survey cover?

**Rest and one oblique comparison suffice for the static source scalar if radial flux vanishes independently. With unknown flux, three directions are necessary and sufficient.** Four directions recover every spherical component. They predict any additional comparison up to the same boost cap with sharp error amplification 5/4.

This is a conditional reduction of the [proper-region experiment](../GRAVITY.md). The [paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1240) and [StaticScalarReadout](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticScalarReadout.lean) cover arbitrary symmetric tensors with five probes. The [static exterior theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2471) already gives a shorter route to attraction alone. Here the additional tests concern the scalar inside or outside, sensitivity to radial flow and a held direction. [Finite algebra in Lean](directions.lean) · [Exact controls](test_directions.py)

## What the observers compare

At one agreed event use a rest observer A and passing observers with speeds and orientations calibrated against A's clocks and radial markers. Each compares the same two nearby preparations on a matched proper ball at fixed proper volume in their own frame. Require a common orthonormal tetrad, action stress T, geometric response G, vacuum term Λ, proper radius ℓ and independent area gain η. The [three regional allowances](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L127) compare the bulk entropy slope to 2π C T(u,u), the area slope to −C(G(u,u)−Λ), and their stationary combination to zero. In units c = ℏ = 1,

    C = 4πℓ⁴/15,   X = G + Λ g − (2π/η) T,
    |q(u)| = |X(u,u)| ≤ (e_bulk + η e_area + e_stationary)/(η C) = ε.

The formulas also propagate errors about nonzero estimates of q. Require invariance of X under rotations fixing the radial direction at that event. In order time, radial and two tangents, put X = diag(a,c,d,d) with the additional symmetric entry X₀ᵣ = f. Stationarity alone need not rule out a steady radial flow. Each direction below is a future unit timelike vector. Its spatial entries are proper velocity components, so divide by the time entry to obtain local velocity.

## Read the scalar

A at rest measures a. Take O± = (2,±1,1,1), with readings o± = 4a ± 4f + c + 2d. The static trace-reversed residual is

    S = (a+c+2d)/2 = (o₊+o₋)/4 − 3a/2,     f = (o₊−o₋)/8.

Thus |S| ≤ 2ε and |f| ≤ ε/4. The paper's witness diag(−1,5/3,5/3,5/3) has |q| ≤ 1 for every Lorentz factor γ ≤ 2 and S = 2. Even with spherical symmetry no number of capped directions improves that worst-case factor. When f = 0 has a separate justification, replace both o readings by o₊. A flux allowance |f| ≤ b adds 2b to the scalar error. Holding out O− then tests the predicted equality. For example (a,f,c,d) = (0,1,−4,0) hides S = −2 from A and O₊ but gives o₋ = −8.

The counts are minimal for exact recovery over the stated vector spaces. Any fixed collection determining S has S in the span of its linear readings, since otherwise a common null direction changes S. Evaluating the metric forces the weights to sum to −1. A single probe then gives a negative time coefficient, against the required +1/2. For unknown f two probes would have to produce the positive definite time-radial block I/2 by weighting two rank-one outer products. Both weights would have to be positive. [Lean](directions.lean) checks this contradiction and the scalar bound.

## A direction held back from the survey

Instead take A, radial R± = (2,±√3,0,0) and tangent T₁ = (2,0,√3,0). Denote their readings by a, p±, h. Then

    c = (p₊+p₋−8a)/6,    f = (p₊−p₋)/(8√3),    d = (h−4a)/3.

These four independent entries require four readings. At f = 0 three suffice by repeating p₊ algebraically. For a passing observer with γ ≤ 2, put t = γ²−1 and z = radial component / √3, so 3z² ≤ t. Predict the reading by

    (1−t/3)a + (z²/2+γz/4)p₊ + (z²/2−γz/4)p₋ + (t/3−z²)h.

The absolute weights sum to 1−z² + max(z²,γ|z|/2) ≤ 5/4. With zero flux the merged weights are nonnegative and sum to one. A useful held observer has γ = 2 and z = 1/2, with the transverse direction turned onto the second tangent. The prediction is (3p₊−p₋+6h)/8. Independent errors bounded by ε on all five readings permit disagreement up to 9ε/4. The gain 5/4 is attained on (a,p₊,p₋,h) = (0,1,−1,1). A transverse anisotropy diag(0,0,1,0) matches diag(0,0,1,1) in all four calibration directions but gives zero instead of 9/4 on the held probe. Agreement on one extra direction cannot establish spherical symmetry.

## What reaches the released body?

For the [static spherical exterior](../../../reciprocal_seam/openwave/experiments/static_exterior/README.md), use zero Λ, a regular centre, no missed surface layer, zero exterior stress, area radius r and the stated geodesic propagation. Only rest balance through the source and rest plus **radial** balance throughout the exterior are required here. The oblique scalar alone does not fix c. With the same boost cap and zero flux the radial residual satisfies |c| ≤ 5ε/3, sharp on the witness above. If radial flow is unresolved use both signs for this bound, then separately justify the static metric and propagation before inferring acceleration.

With M = ∫ρ (dr/dℓ_proper) dV measured on the same source and G_N = 1/(4η), the [first integrals](../../../reciprocal_seam/openwave/experiments/static_exterior/Exterior.lean) and their finite residual give the inward area-radius acceleration error at release,

    a_in − G_N M/r² = (∫₀ʳ a(s) s² ds)/(2r²) + r c(r)/2.

A uniform rest bound ε through r and the exterior radial bound therefore cost at most rε. A positive lower bound needs G_N M/r² above this and the other calibration errors. Repeat at distinct radii. All bounds here hold at fixed calibrated directions, radius and gain. They count orientations per location, not radial samples or individual trials.

The [v4 work comparisons](screening.md) do not identify a proper-ball stress, measured area response, common geometry or these velocities. No direction in this calculation is inferred from screen coordinates. The controls are exact algebraic examples, with the physical premises still open.

~~~sh
p=model/candidate_laws/reciprocal_seam_v4/openwave/row_26
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$p/test_directions.py"
(cd Lean && lake env lean -DwarningAsError=true "../$p/directions.lean")
~~~
