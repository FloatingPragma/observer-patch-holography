# Can the same source predict an angular size and a diamond volume?

**One calibrated short-volume contrast predicts a second comparison without fitting gravity's strength.** Under the common field equation, a small target opposite the scalar beam subtends a larger solid angle. The parallel direction has zero first-order shift. At two specified affine distances, a difference of angular responses must equal **.09974345** times the moving observers' short-volume contrast in unit curvature lengths. The equation and the physical light, distances and volumes still need independent justification.

[Receipt](beam_optics.json) · [Replay](beam_optics.py) · [Checks](test_beam_optics.py) · [Scalar input](../row_26/null_beam.md) · [Diamond calibration](../row_26/diamond_frames.md)

## 2a · Use the same preparations

Take the first trigger panel on Level 202 group 4077605815. Homes 1359201950 and 1359201945 supply the fifth-write calibration. Taps 1538…1541 on the two prepared colour guides report the signs. The [source receipt](../row_26/null_beam.json) fixes the manifest, profiles, timing and controls. In its increasing A convention, the central event is m=1/2, r=0 and A★=.5138000163. Write x for the first transverse axis in the [calibrated frame](../row_26/harmonic_stress.md).

Use the same signed combination δ of the three untagged displacement slopes at zero squared amplitude. The flat profiles are p, (1−p²)/2, (1+p²)/2, with p=A−A★−x and signs +,+,−. Their signed squares cancel. Their two-point contrast is −(p₂−p₁)²/2 and the signed product of their gradients is dp ⊗ dp. At the two **unboosted** tips, dividing the recorded flat contrast by −2R² with flat radius R gives unit strength to within 10⁻¹⁰ on all three grids. The two moving tip readings are held checks. Their flat speeds differ from their local speeds.

Use the effective conformal field on g=A⁻²η with unit de Sitter radius, identical vacuum subtraction and common metric for matter and light. The physical scalar profiles are A times the flat ones. The diagonal cancellation and its derivatives remove their improvement terms, giving

    δT = A² dp ⊗ dp,       ρ★ = A★⁴ = .06969096.

This signed source comparison is null and trace-free. It describes the prepared field limit. The sign detector has supplied no test light or screen.

## 2b · One angular prediction

C at the central event resolves two independent small angular separations. A perpendicular screen reports the corresponding proper area Σ. Equivalently, C measures the solid angle Ω of a calibrated small target on its past light cone. Use the point-pencil limit and the [orthonormal screen convention](sky_shape.md). Define L=δ log(Σ/Ω), so at fixed target area a negative L means a larger observed solid angle.

At C normalize affine distance λ by unit absolute frequency relative to C's clock. Follow rays toward increasing A, the past orientation for an expanding patch. Define θ relative to +x in this orientation. The co-directed ray has cos θ=1. Hold the initial direction and affine distance fixed across arms. This requires independently calibrated propagation, for example local frequency ratios and local length elements along the ray with dλ=dℓ/(frequency ratio). A schedule or an observed angular size alone does not supply λ.

For a null geodesic the constant flat tangent rescales by A². Thus A=A★/(1−λ), dx/dA=cos θ, and along the background ray the common equation predicts

    δRic(k,k) = κ ρ★ (1−cos θ)² /(1−λ)⁶.

Here the variation includes the tangent's null normalization. The vacuum metric term vanishes on the **actual** null ray in each arm. Equivalently vary Ric−3g, which vanishes on the reference, so displacing the path adds nothing at first order. All rays to λ=1/8 remain inside the preparation. Their original m±|r| differ from 1/2 by at most .18558 using the calibrated tetrad.

On a parallel orthonormal screen the two Jacobi columns obey D″=−𝓡D with D(0)=0, D′(0)=I and tr 𝓡=Ric(k,k). In de Sitter 𝓡=0, so D=λI. Varying log det D at affine distance l gives the linear optical focusing law

    L(l,θ) = −∫₀ˡ (l−λ)λ δRic(k,k) dλ / l
           = −κ ρ★ (1−cos θ)² J(l),
    J(l) = l²(10−10l+3l²) / [60(1−l)⁴].

A first-order Weyl shear drops out of this determinant, even if the image shape changes. This uses an initially regular vertex pencil, no caustic, a shear-free reference and geometric optics. The [test](test_beam_optics.py) propagates both columns in flat coordinate distance with and without a rotating traceless tide, using the three profile gradients separately. Reversing the A orientation changes the denominator along the ray to (1+λ)⁶ and reverses the co-directed axis.

| l | L parallel / κ | L transverse / κ | L opposite / κ |
|---:|---:|---:|---:|
| 1/16 | 0 | −.00005513 | −.00022053 |
| 1/8 | 0 | −.00027236 | −.00108944 |

## Eliminate the common strength

In the same preparations two moving observers compare calibrated four-volumes between tips on their own geodesics at ±τ/2 about C's event. Use the [short-diamond coefficient](../row_26/diamond_frames.md)

    cᵥ = lim 4 δ log[Vᵥ(τ)/(16 Vᵥ(τ/2))] / (3τ²)
       = κ ρ★ (1−v)/(30(1+v)).

The last equality uses the null source and matched frames. With v=±.6 along x, let Cᵥ=c₋.₆−c₊.₆=κρ★/8. Write ΔL for the value at 1/8 minus the value at 1/16. Then

    ΔL_parallel − ΔL_opposite = 32 [J(1/8)−J(1/16)] Cᵥ
                               = .09974344764 Cᵥ.

The two lengths cancel a constant log-response offset per direction. The transverse contrast gives one quarter of this prediction. Freezing the convergence at its central value gives **.0625** instead. Absolute errors e per L and d per c cost at most 4e+2|b|d at coefficient b. To separate the coefficients require disjoint residual allowances and a resolved nonzero Cᵥ. Include finite-duration extrapolation and distance errors. A change δ log l adds 2 δ log l at the reference and can imitate focusing.

**What would count as independent evidence?** At a single point the limiting parallel-minus-opposite coefficient divided by l² is (16/3) Cᵥ for *any* common Ricci perturbation. Both sides then read just the same off-diagonal entry. The finite change with distance, the unshifted parallel calibration and the transverse prediction test more than that identity. The purely local sign records do not establish a physical diamond measure, a light ray or an affine ruler. This comparison concerns angular area, leaving centroid bending, arrival time, a static force law and the absolute strength open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.beam_optics"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_beam_optics"
~~~
