# One mean of signed chords tests one local source projection

**A rest observer can test a single Einstein contraction with a mean of six spatial comparisons.** No density of markers enters. The [scalar count experiment](../consensus/local_source.md) gives the matter-side targets. Proper geodesic distances and the identification of the same ball on both instruments remain independent premises.

[Constant-curvature and motion controls](test_mean_chord.py) · [Distance expansion](tetra_ranges.md) · [Area at fixed volume](cap_curvature.md)

## 2b · The proposed reading

On matched preparations choose the same central event O and observer with unit time axis u. In a convex spatial rest section through O, start three unit radial geodesics e₁,e₂,e₃ orthogonal at the reference. For i<j take the positive i ray and **both** signs of the j ray. Measure the two distances a,b from O and the distance d between their endpoints. Use intrinsic proper lengths. At the blank a=b=ℓ. Allow smooth changes of lengths and bearings, keeping the two j rays opposite at O. Keep the same six weights.

For the unit de Sitter reference use a totally geodesic section. For comparison also allow a flat reference. Compute

    Q = (cos d − cos a cos b)/(sin a sin b)      unit de Sitter,
    Q = (a² + b² − d²)/(2ab)                     flat,
    J = 18 mean(Q)/mean(ab).

Each formula returns the included angle's cosine exactly on its unchanged reference geometry. Thus motion alone cancels, even with unequal radial lengths. With flat blank and fixed equal lengths J=9(2ℓ²−mean d²)/ℓ⁴.

For a,b comparable to ℓ, blank sectional curvature k₀ and angle θ between the chosen rays, the normal-coordinate distance expansion gives

    Q = cos θ + (ab/6)(kᵢⱼ−k₀) sin²θ + O(ℓ³),

where kᵢⱼ is the sectional curvature at O. Indeed the squared chord differs from the reference cosine law at the same a,b,θ by −a²b²(kᵢⱼ−k₀) sin²θ/3 + O(ℓ⁵). Require the same remainder order after differentiating with respect to preparation. The angular terms cancel in pairs and at the blank each plane has kᵢⱼ=k₀. Thus

    δJ → Σᵢ<ⱼ δkᵢⱼ = δScal₃/2 = δG(u,u).

The last equality is the Gauss constraint with zero blank extrinsic curvature. The result includes variation of the unit normal. An error ε on each squared chord slope with radii exact costs at most 9ε/(ℓ² sin²ℓ) in the curved decoder, or 9ε/ℓ⁴ in the flat one. Radius, antipode, matching and truncation errors need their own allowances.

## Sign and scope

The fixed-proper-volume area derivative is −(4πℓ⁴/15)δG(u,u) to leading order. With independent η and the shared stress and equilibrium premises, the target for δJ is (2π/η)δT(u,u). The prepared flat scalar example gives −.087 in the rest frame and +1.7044667 in the held reverse frame, before this factor. Comparing either one alone tests only that projection. The [ten-frame bound](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L160-L193) requires the corresponding comparisons across the whole set. A [single causal four-volume](tetra_probe.md) does not supply this spatial contraction.

The test imposes synthetic constant sectional curvature slopes equal to one third of each target in units with coupling one. It uses exact spherical or hyperbolic distances, varying both lengths and bearings. At ℓ=.04 the recovered slopes miss by less than .001. With curvature unchanged, the residual is below 10⁻⁷. Omitting the negative rays, pretending the lengths stayed fixed or misaligning the opposite rays each gives a false magnitude above 500 in these controls. No charged reach time or uncalibrated optical chord is treated as a proper length.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mean_chord"
~~~
