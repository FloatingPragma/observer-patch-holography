# Which gravity source fits the same field readings?

**One two-sided experiment can separate a family of actions that agree in the vacuum and on the exterior mass.** Change one field mode entirely inside a region. Its regional entropy and the local field readings on the reference rim stay fixed. If the region's area is stationary at fixed proper volume, this selects the conformal coupling within the family below, conditional on the common metric response. The physical stationarity premise is open.

[Common action](shared_metric.md) · [Boundary calculation](RimBalance.lean) · [Constant-field control](curvature_shift.py) · [Results](curvature_shift.json) · [Tests](test_curvature_shift.py) · [Two-sided algebra](SqueezeCap.lean)

## Why a fixed vacuum cannot select the action

Use horizon units. Compare the [conformal action](../row_28/current_field.md) with the family obtained by adding

    ΔI = −(λ/2) ∫ √|g| (Scal−12) Φ² d⁴x.

At Scal=12 all members have the same fixed-background field equation. The added term also vanishes on a linear transverse traceless metric change about this vacuum. It alters the metric variation, hence which source would curve space. Holding the vacuum subtraction fixed, write U=δ⟨Φ²⟩ for the response to a preparation. On the reference slice the added stress is

    λ [Ricₐᵦ U + (gₐᵦ □−∇ₐ∇ᵦ)U].

On the [original six waves](current_ball.md) U vanishes everywhere. Their agreement could not select λ. A physically established field law on a second curvature with nonzero Φ could do so directly. Merely changing the gain in the reconstruction would supply that law.

## An independent pressure comparison before any area test

On the same scalar guide compare the [six-wave contrast](current_ball.md) with one of its waves, ψ=±√2 (m−m★), equiprobable and compared with vacuum. Retain every outcome. The homogeneous linear wave and the contrast have **identical conformal stress throughout the patch**. In flat units the first has energy density 1 and canonical pressure 1. The improvement subtracts (∂²ₘψ²)/6=2/3 from every pressure. Conformal transport gives density m⁴ and pressure m⁴/3 for both in the comoving orthonormal frame.

For the isolated wave U=2m²(m−m★)². Its extra pressure per λ is 3U−m²U″+mU′=6m²m★²−10m⁴. Its extra energy density per λ is −3U−3mU′. At m=m★ both densities therefore agree for every λ and the pressure difference is **−4λm★⁴**. The ratio of pressure to energy for the isolated wave is 1/3−4λ. A positive time window entirely above √(3/5)m★ keeps the pressure difference's sign. Only at release does the extra energy vanish in that window.

The [finite preparation check](test_curvature_shift.py) starts from the signed v4 turns at N=32, 64 and 128 sweeps per unit delay. At finite spacing the six-wave diagonal carries a residual −m²/(3N²). At m★=1/2 the predicted pressure difference per λ in units of m★⁴ is therefore −4+4/N² and the predicted energy difference is −12/N² in the same units. The test differentiates the measured profile contrast at five settings and checks both predictions. At N=128 the absolute density mismatch per unit λ is below .000733 in these units. This checks preparation precision under the field map.

Measure the pressure independently through work on a small calibrated longitudinal strain, reversing the strain on fresh copies at fixed proper duration. Use the same two preparations and subtract their work slopes. A receiver sensitive only to elapsed exposure would give a false zero at release. Require nonzero independent strain sensitivity, common volume and sign calibration, finite-window and finite-guide error bounds. The [signed contact test](metric_contact.md) and [six-holder work test](strain_work.md) concern other apparatus. A joint calibrated strain on this scalar guide is open. Computing the pressure from the proposed action would not test it.

## The finite region removes a degeneracy

Use a round cap of radius 0<a<1 in the time-symmetric de Sitter section. To use the prepared field set its gain A=m. Choose the central m₀ with 0<m₀<q(a)/(1+a) so the entire cap diamond and a collar fit the prepared delay domain. Write q(x)=√(1−x²), b=q(a), F=(q−b)/a. Use V to denote **the integral of U**, keeping the proper volume fixed. Let B be its surface integral. The extrinsic curvature vanishes. With Δ the spatial Laplacian the extra normal source per λ is −3U−ΔU. Since Δq=−3q, F=0 and ∂ₙF=−1 on the rim, Green's identity gives

    H = ∫ F(−3U−ΔU) dV₃ = 3b V/a − B.

For the common action the [area identity](cap_curvature.md) requires η δArea=−2π(T_F+λH), where T_F is the weighted conformal stress. The boundary term from the curvature coupling is −2π(1/6+λ)B. The untagged field entropy derivative on the reference is Y=2π(T_F+B/6). Thus

    δS_total|volume = Y + η δArea − 2π(1/6+λ)B = −6πλ b V/a.

The [Lean proof](RimBalance.lean) checks the algebra and the bound |λ|≤εa/(6πb|V|) when V is nonzero and the total residual is bounded by ε. No spherical symmetry of U enters. Control of all errors, including the physical region and the vacuum subtraction, is necessary to use the bound. A different edge prescription or definition of held volume requires redoing the inference.

Two instructive losses of sensitivity follow. At the horizon b vanishes. And when U vanishes in a collar, the static total energy shift ∫q(−3U−ΔU) dV₃ vanishes by integration by parts. Consequently the [two exterior apertures](annular_light.md) can predict the same mass for all λ. The interior comparison matters.

**Control with a known nonzero rim.** For the constant plateau at m★=1/2, U=m★²/q², V=4πm★²(a/q(a)−asin a). The [radial calculation](curvature_shift.json) uses ΔU=6m★²/q⁴ directly. At a=1/2 the total slopes for λ=−1/6, 0 and +1/6 are +.918863, 0 and −.918863. At resolution 8 the count detector underestimates the limiting plateau entropy by about .75%. Also, the squared displacement is a one-sided drive. A maximum at its endpoint would give only a sign restriction.

## A two-sided comparison inside the cap

C chooses a smooth real profile h supported strictly inside, normalized by ∫h²dV₃=1. Use the canonical field X=Φ(h) and normal derivative P=Π(h) with [X,P]=i. Supply a local unitary exp[−it(XP+PX)/2] for both signs of t. D measures the diagonal covariance changes on fresh copies and checks the collar. On the initial section

    Φ_t = Φ + (exp(t)−1) h X,       Π_t = Π + (exp(−t)−1) h P.
    ∫ ⟨Φ_t²−Φ²⟩ dV₃ = (exp(2t)−1) ⟨X²⟩.

The diagonal differences use the common reference subtraction. In particular B=0 and V=2⟨X²⟩>0. An uncertainty bound gives V≥1/(2 Var P) for finite momentum variance. The [finite proof](SqueezeCap.lean) checks the weighted changes, uncertainty implication and selection by a differentiable two-sided maximum.

On a compatible split or finite oscillator register the unitary is internal, preserving the regional entropy exactly. Only the boundary marginal must be unchanged. Correlations between the interior and the rim can change. In the field limit use vacuum-subtracted entropy with a split collar, or the differentiable modular first law on this local orbit. A regular canonical pair smeared inside the diamond generates the required one-mode unitary in its local von Neumann algebra. This requires access to both quadratures. No exact canonical commutator exists in finite Hilbert dimension.

### Independent check of zero weighted stress

The following check uses only the reference two-point function and conformal stress. Use a unit three-sphere as a convenient extension of the round slice and extend h by zero. The conformal vacuum at the reflection time has covariances C_Φ=(2A)⁻¹ and C_Π=A/2 with A=√(−Δ+1). To see the local identification, in cylinder time u and unit sphere points n use m=m₀ cos u/(n₄+sin u), **r**=m₀ (n₁,n₂,n₃)/(n₄+sin u). Use the patch n₄+sin u>0. On u=0 this is the required slice. The [prepared kernel](../row_28/current_field.md) becomes

    cos u cos v / {8π² [cos(u−v−i0)−n·n′]}

up to complex conjugation for the chosen time orientation. The degree ℓ spherical projector at angular distance χ has kernel (ℓ+1) sin((ℓ+1)χ)/(2π² sin χ). Summing with weights exp[−i(ℓ+1)(u−v−i0)]/[2(ℓ+1)] gives the cylinder factor. At u=v=0 one obtains the stated field and normal derivative covariances. Only their restrictions to the cap are used.

Extend F=(n₄−b)/a across the sphere. The variation vanishes outside the support and there is no boundary term. The weighted improved energy is the quadratic form (Π F Π + Φ D Φ)/2 with

    D=−∇·F∇+F−ΔF/3 = (A²F+FA²)/2 + ΔF/6 = A F A.

Indeed A has eigenvalues ℓ+1 and multiplication by n₄ links degrees ℓ and ℓ±1. Thus [A,[A,F]]=n₄/a and ΔF=−3n₄/a. The first derivative of the weighted energy is ⟨h,D C_Φ h⟩−⟨h,F C_Π h⟩=⟨h,[A,F]h⟩/2=0 for real h. Smooth support keeps these matrix elements finite. No metric equation enters this stress calculation.

### A check of the apparatus

In the [four coupled oscillators](squeeze_cap.py) the reference is proportional to exp(−K), with K=(Σ(qᵢ²+pᵢ²)+Σ(qᵢ₊₁−qᵢ)²/2)/2. Proper weights are (1,2,3,1)/7, qᵢ=√wᵢ Φᵢ and likewise for pᵢ. Choose h=√(7/6)(1,−1,1,0). The [calculation](squeeze_cap.json) gives V=1.0003829, zero rim response, unchanged entropy 3.30493 nats and zero modular slope. Omitting the momentum adjustment preserves the field readings but breaks the canonical commutator and gives apparent modular slope 1.20455. [Independent checks](test_squeeze_cap.py) cover both signs. This apparatus illustrates the comparison. It supplies no v4 geometric reading.

**The single missing observation in this selection test**, conditional on physical preparation, common geometry and the action family, is a stationary area along this two-sided path at fixed proper volume. The field entropy and scalar contact term have zero slope. The geometric area term is the comparison to test. An independently proved saturated [entropy ceiling](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) on that path could replace direct measurement. One such path selects λ within this family. Establishing the full family of Einstein premises from stationarity alone requires the other directions too.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.curvature_shift` and the neighbouring `squeeze_cap` module from the repository root.
