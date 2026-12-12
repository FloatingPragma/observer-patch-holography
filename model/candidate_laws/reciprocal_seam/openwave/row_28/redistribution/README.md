# Three electric loops predict a magnetic energy

[Single transfers at different delays](pulse/README.md) recover the same response on the complete Level 2 sphere. A [two-circle test](pulse/DISK.md) separates that electric result from the physical calibration needed for Λ.

**Observer 0 can infer four area weights from the electric returns of its three incident face circuits.** On the complete Level 2 chart they are 5/6, 1, 7 and 907/6. The last weight belongs to the rest of the sphere. With no change of parameters the same response matrix predicts the minimum magnetic energy for a new preparation. A single comparison on the electric seams recovers **206729/63490**, exactly the prediction.

The independent variable in this energy experiment is a redistribution of magnetic flux. The same formula, evaluated on varying *area shares*, would give the metric of a round three-dimensional space. An independent range or wave measurement is needed to make that change of variable physical. In fact every nonzero combination of the three launches immediately excites structure inside the fourth group.

[Design](DESIGN.md) · [Exact readings](record.json) · [Replay](read.py) · [Controls](test_cost.py) · [Scalar implications in Lean](Cost.lean)

## What the observers do

Use the registered [complete-sphere face chart and staggered field step](../../../SPEC.md#declared-construction). In three repeat preparations the observers on one rim launch a unit circulation with zero magnetic difference. Observers on all three rims compare the outgoing electric differences with a parked copy, sign them around each circuit and report to observer 0. Each launch gives three numbers per step for 187 steps including the launch. The [one-loop protocol](../operational_endpoint/README.md) gives the inverse response on each launch. Its squared-residual check proves that the proposed polynomial annihilates that launch. The same polynomial then evaluates the cross responses by linearity. The chart supplies a trial polynomial. The returned scalar sequences certify it.

Let C be the seam-by-face incidence, A the diagonal face weights, K = CA⁻¹Cᵀ, X the three selected columns of C and J = XᵀK⁺X the measured matrix. Write a for the three weights and b for the total of all other faces, with W = Σaᵢ+b. The closed-chart identity for any linear combination gives by polarization

    J = diag(a) − aaᵀ/W,       H = J⁻¹ = diag(1/a) + 11ᵀ/b.

All three off-diagonal entries of H must agree. They give 1/b = 6/907. Subtract it from the diagonal entries and invert to recover each aᵢ. This inversion needs no census. Check against the independent corner count and obtain W = 160. The common amplitude, the field step and the orientation standard are supplied. The receiver uses distributed rim comparisons. Among 317 reachable homes 184 give three independent whole loops, 107 give two and 26 have none. Restricted to the seams of the home itself the ranks are two, one and zero respectively.

## A prediction on a second preparation

Specify three group fluxes v = (1,−2,3) and balance them with −2 on the outside group. Start at zero electric difference. For each group of weight a and mean magnetic field m, the sum of Aᵢ Bᵢ² equals a m² plus the sum of Aᵢ(Bᵢ−m)². The minimum energy for fixed group fluxes is therefore vᵀ H v / 2. It occurs exactly at uniform field within each group.

In the simulated magnetic trial, the first electric change reads CB/3. Starting on any face, follow measured differences across the chart, check consistency on loops, and fix the additive constant by the prepared zero total flux. Evaluate the initial energy using the registered weights. It equals the electric prediction. Add opposite unit fluxes on two outside faces and preserve every group total. The readout increases by **35/58**. Both experiments use the same c2 calibration and commissioned fields. This checks one physical consequence of the electric comparison within the model. It does not independently calibrate a unit of proper area.

## Do the three readings evolve on their own?

After acquisition we used just the first two matrices G = XᵀX and L = Xᵀ(I−K/9)X. Immediately after an electric launch Xu the magnetic field is −A⁻¹CᵀXu/3. The first three fluxes are −Gu/3. The magnetic part of the quadratic energy exceeds the minimum for those fluxes by

    uᵀ D u / 18,       D = 9(G−L) − G H G.

This is a statement about the magnetic contribution. The full conserved energy also includes electric and staggered terms. D has positive leading minors 1790/907, 2673/907 and 1574378/20861. Thus **every** nonzero launch gives a nonuniform response outside. Equivalently KX has a component outside the span of X for every nonzero launch combination. Indeed D is the residual Gram matrix on projecting K^(1/2)X onto K^(−1/2)X on its range. This rules out an autonomous update on this three-dimensional span. An effective description with memory remains possible.

A second control uses the very same law. Order faces by weight and index. All **398** pairs of disjoint incident triples matching the three weights and all nine initial readings differ on at least one next self reading. The pairs overlap each other and are an exact enumeration, not independent trials. At homes 9 and 46 the weights are 1,1,2 and all three next self readings differ. This improves on the planned adjacency control by using actual sites. The [local test on Level 202](local/README.md) asks which conclusions persist regardless of the missing distant records.

## Where a round spatial geometry would enter

For positive shares p = (a₁,a₂,a₃,b)/W, a hypothetical redistribution da = W dp at fixed W has squared cost, after dividing the dual quadratic form by 4W,

    dσ² = ¼ Σᵢ dpᵢ² / pᵢ = Σᵢ d(√pᵢ)².

This identity gives a patch of a unit three-sphere because the four square roots have unit norm. Put p₄ = 1−r² and pᵢ = r² nᵢ² with n a positive unit three-vector. Then

    dσ² = dr²/(1−r²) + r² dΩ².

The coefficient for changing only the sum s of the first three weights while keeping their proportions is 1/s+1/(W−s), which the dual response at observer 0 gives as 5760/48071 before normalization. The square-root map covers one orthant. Neither a full sphere nor a preferred number of dimensions follows from arbitrary regrouping. At fixed weights the cost on flux increments is a constant quadratic form, hence flat. Varying the weights gives a different family. A stationary shell interpretation of 1−r² cannot be inferred from the algebra alone.

**An independent comparison that could decide the identification.** Require the same protocol to assign p to neighbouring events in an observer's reconstructed rest space. Measure local phase gradients k in the first three shares and proper angular frequencies ω of light with calibrated speed c. If the inverse spatial metric is 4J/(WR²), every such reading obeys

    4 c² kᵀJk / (W ω²) = R².

Six k kᵀ spanning the symmetric three-by-three matrices fix all components by the null dispersion relation. A seventh tests the result. The rule must hold across the patch with a common scale, or come with an extension theorem and error bound. None of the first-return comparisons measures these phase gradients.

Suppose that comparison establishes proper spatial distance R dσ on an open patch and the independently calibrated area is A₀ = 4πR². In units c = 1 the [normal Einstein constraint](https://arxiv.org/abs/gr-qc/0703035) with normal stress ρ and extrinsic curvature tensor Kₛ gives

    Λ A₀ = 12π + A₀ [(tr(Kₛ)² − tr(Kₛ²))/2 − κρ].

Hence a time-symmetric vacuum slice would suffice, even without a horizon survey. The sign and amount of that correction matter. For example Kₛ = h g in vacuum gives Λ = 3/R² + 3h² for the same intrinsic curvature. The measured loop returns do not establish time symmetry. [Lean](Cost.lean) checks the scalar inverse, cost, radial orthogonality and constraint algebra. The [proper-area calibration](../static_cap/README.md), light comparison and vacuum assumptions remain open.

## Replay

Release `20261203-electric-seams-v1`, seed 2026120113, run manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The receipt includes the Level 2 archive digest and exact sequence hashes. Run from RER with SymPy and the research environment.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/redistribution
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Cost.lean")
~~~
