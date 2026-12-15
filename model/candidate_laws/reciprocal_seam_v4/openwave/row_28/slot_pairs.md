# Do two receivers share the same slot choice?

**A shared random choice and independent choices give identical individual mean gains. They predict different joint readings.** Four pairs of existing launches distinguish them. A shared draw also breaks the factorization required for a single scalar gain on the original cuts.

[Reproduction and angular check](test_slot_pairs.py) · [Ten probes](ten_rays.md) · [Field calibration](affine_patch.md) · [Separate detector test](field_contrast.md)

## 2a · Measure a product before pooling

Use the [duration detector](../row_26/member_duration.md) on Level 202 group 4077605815, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Reuse the two opposite third-axis probes, pairing their ends instead of comparing each with the same central preparation. Take

    Xᵢ=(.7,0,0,.1i),      Yⱼ=(.3,0,0,.1j),      i,j ∈ {+1,−1}.

On fresh copies uniformly permute the vacancy slots 0,2,3 before release. This is a supplied preparation operation. Keep all other settings in each panel fixed. For each permutation π, measure the mean excesses Aπ with independent delay draws and copies. Compare their products for common π at both ends against products with independent π,σ. The observer can form the contrast

    mean [(Aπ(X₊)−Aπ(X₋))(Aσ(Y₊)−Aσ(Y₋))].

It vanishes with independent draws. With a common draw the calculated delayed readings give **.00133091** at incoming field 0 and **.00140234** at −1, in squared action units per matched count squared. Each difference has magnitude below .054. With absolute error .0001 per excess, the product costs at most 2(.054)(.0002)+(.0002)² < .000022. This assumes exact lottery weights. The test needs no absolute covariance calibration.

To predict this from the recurring gain A=p₀m+p·r, the real permutation action on the two difference modes sends the third Pauli direction to three unit vectors in the x,z plane 120° apart, each twice. Indeed a cyclic permutation rotates the real mode plane by 120° and the Pauli plane by twice that angle. The swap of the first two slots fixes the original axis. The mean projection on p vanishes and its mean square is (pₓ²+p_z²)/2. Put

    U=.21 p₀²,     C=.005(pₓ²+p_z²),     s=ij.

The mean product is U for independent draws and U+sC for common draws. The contrast measures 4C. A single central reference with r=0 erases this distinction. The delayed products agree with these predictions within 10⁻⁸.

## 2b · Four different scalar prescriptions

Read signed separations separately by [exchange comparisons](../row_26/neutral_collision.md) on matched preparations. The two-copy apparatus uses its own neutral exterior. The original value S₀=−.14−.02s survives a common permutation. Independent permutations give S₀ with probability 1/3 and S₁=−.14+.01s otherwise. All pairs are strictly timelike, so the angular formula has no pole. Conditional on unequal directions the gain product has mean U−sC/2.

| What is averaged | Computed W | Field 0, same signs | Field 0, opposite signs |
| --- | --- | ---: | ---: |
| Independent gain choices only, original cuts | U/S₀ | −.145105 | −.193473 |
| Whole outputs, common rotation | (U+sC)/S₀ | −.147185 | −.190701 |
| Whole outputs, independent rotations | (U+sC)/(3S₀) + 2(U−sC/2)/(3S₁) | −.167269 | −.167492 |
| Inputs before estimating cuts and gains | U/(−.16) | −.145105 | −.145105 |

Pooling the inputs erases r at each end. Pooling individual gains while retaining the original cuts gives a consistent affine gain p₀m. To test **any** scalar gains on the original cuts, form the matrix Nᵢⱼ=S₀Wᵢⱼ. If Nᵢⱼ=f(Xᵢ)h(Yⱼ), its determinant vanishes, even allowing nonlinear and different calibrations at the two ends. Averaging whole outputs with a common draw instead gives determinant 4UC, above .000030 in both panels. Independent whole-output averaging gives a determinant above .0002. Neither represents one product on the original cuts.

These are predictions for the inverse kernel. The observer contrast above measures the settings correlation through the material action. It does not show that a field detector couples to that action, or which averaging protocol a physical field would realize.
