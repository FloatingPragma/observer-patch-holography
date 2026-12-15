# The smallest curvature claim from one observer's records

**One strictly positive, calibrated excess of curvature would suffice to rule out unchanged vacuum geometry on the tested variation.** The prepared Maxwell comparison gives a signed modular response with a positive lower bound. The inference to geometry still needs the physical region, entropy and area identifications below.

[Plan and literature](../GRAVITY_PLAN.md) · [Packet comparison](sky_pair.md) · [Numbers](first_curvature.json) · [Calculation](first_curvature.py) · [Checks](test_first_curvature.py) · [Conditional proof in Lean](FirstCurvature.lean)

## 2a · One centre and one signed change

Use the crossed preparation of [the sky experiment](sky_pair.md) on the free Maxwell comparison in 3+1 dimensions. At a marked event on C's clock take a rest ball of radius ℓ and use field comparisons in its causal diamond. Receiver D must be able to compare the corresponding tests after transforming bearings and delays. The radii are in the prepared spectrum's inverse-frequency units, with c=ℏ=1. These are **effective-field predictions**. No settled v4 history has been identified with this packet preparation and region.

The calibrated change t mixes the vacuum coherently with the two-packet amplitude. Use the exact paired probabilities at t=±1/8 to recover the derivative at zero. Measure the electric and magnetic phase hits with a centred window of half-width ℓ/2. The site measures both contributions. In the crossed preparation only the electric one contributes at the centre. Reversing the second of two parallel packets cancels the first-order energy response there. Erasing the phase eliminates the signed contrast. An unsigned change in total excitation probability cannot distinguish these cases.

## From the local comparison to the CFT ball

The [vacuum modular Hamiltonian of a conformal ball](https://arxiv.org/pdf/1102.0440#page=10) fixes a weight once the **local algebra, vacuum, stress normalization and spacetime ball** have been identified. In this comparison use the field-strength algebra without an extra boundary centre. Require differentiability of the relative-entropy comparison, or a regulator with a controlled first-law limit. On a fixed flat reference the first variation of vacuum-subtracted entropy is then

    δS_CFT = 2π ∫_{r<ℓ} (ℓ²−r²)/(2ℓ) δ⟨T₀₀(r)⟩ d³x.
    Cℓ = ∫_{r<ℓ} (ℓ²−r²)/(2ℓ) d³x = 4πℓ⁴/15.

This statement concerns the full local field algebra. The entropy of the one-bit pointer is a different quantity. Reading the stress via that pointer uses the packet family, the known transverse response and the effective action. The [OPH modular conditions](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) at `thm:conditional-cap-modular` give a separate route to this weight. The two routes need their own domain checks.

A useful simplification is that the centre reading bounds the whole integral for this preparation. Let τ=2AₐAᵦ>0 be the point slope. The two temporal window factors are positive and at most one over the bands. The crossed window slope, with a measurement error subtracted, gives a lower bound τ₋. Each term in the spatial slope contains cos((p+p′)·x), with |p+p′|≤5. Angular averaging gives sinc. Since 1−sinc z≤z²/6, and the kernel-weighted mean of r² is 3ℓ²/7, the absolute fractional error relative to the crossed point slope is at most

    b = 2·25·(3ℓ²/7) / [6(15/16)²] = 256ℓ²/63.

The factor two bounds the absolute sum of the electric and magnetic dot products. The angular means at the centre give (15/16)² for the crossed preparation. With b<1 a rigorous floor is k=2π Cℓ (1−b)τ₋. This bound uses the prepared angular and spectral support. Quadrature provides an independent check.

| Radius ℓ | Predicted δS_CFT by quadrature | Conservative lower bound k | Maximum b |
|---:|---:|---:|---:|
| 1/4 | .000831005 | >.000644 | 16/63 |
| 1/8 | .000053911 | >.0000504 | 4/63 |

Use nats per unit t. The chosen absolute probability allowance 10⁻⁹ per electric arm includes numerical rounding. It describes a required resolution for these particular floors. It is no assertion of achieved sampling accuracy. The lower bound subtracts twice this allowance times exp(1)(1+t²)/(tλ²) at t=1/8. The test uses exact orientation and timing. Carry errors in these assumptions, including missing bearings, independently. A strictly positive result only requires a resolved signed contrast and b<1 before the other errors below.

The numerical check integrates the normalized kernel 15 j₂(z)/z² with z=ℓ|p+p′|. It uses both frequency bands and both angular caps. For the opposite axes the transformed polarization dot sum reverses under a common quarter-turn around z, while the radial weight is fixed. The ball integral of the first variation vanishes. The [checks](test_first_curvature.py) also compare two quadrature orders.

## 2b · Where gravity would follow

Work with the same family of preparations at fixed proper three-volume, the same transported rest frame, the same vacuum convention and a fixed positive η, calibrated independently. Denote the actual material entropy slope by s, the area slope by a and the change of the rest contraction of the Einstein tensor relative to vacuum by G. The three obligations are

    s ≥ k − e_b,       |s+ηa| ≤ e_s,       |a+CℓG| ≤ e_a.

The first error includes transferring the vacuum-ball comparison to the moving boundary, matter stress and admitted finite records. The second covers stationarity. The third covers the small-ball geometric expansion at fixed volume with its calibration and remainder. Each uses the same units as its left-hand side. [The proof](FirstCurvature.lean) yields

    η Cℓ G ≥ k − e_b − e_s − η e_a.

A strictly positive right side implies **G>0** in this direction. Comparing to the same vacuum removes a fixed cosmological term. No separate measurement of a weak attraction is required. The implication is finite and local. Extrapolating to a smooth field equation needs controlled refinement. A passing test would establish a sourced curvature variation. Predictions for steady masses, exterior motion and light require further hypotheses.

### How to avoid measuring the small response itself

Use [stationarity on the shared record](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean). For a lossless uniform refinement at equilibrium let d be the slope of the mean log number of compatible exterior completions. If |s+d|≤e₁ from the occupied record law and |d−ηa|≤e₂ from an independently established calibration on this domain, then one may take e_s=e₁+e₂. The latter can follow from a structural area law up to a function only of fixed volume. A calibration on vacuum alone leaves its derivative on perturbed preparations free.

Ordinary capacity saturation by itself has the wrong sign. At an interior point of equality, S≤ηA implies s=ηa. A ceiling on S+ηA at fixed volume implies s=−ηa. Both saturations on the same two-sided variation would force s=0. The [Lean proof](FirstCurvature.lean) and [two-sided control](test_first_curvature.py) distinguish these statements. A light-sheet bound has different variables and should not be relabelled as either identity on a rest ball.

**Current stop.** The Maxwell calculation is a positive source candidate on a limiting field comparison. Independent delivery and preparation on the finite law, the correct regional entropy including its centre, and the boundary-to-area map on the same perturbed region are open. No value is inserted for any of the three unknown errors. The [observer 0 diamond test](diamond_capacity.md) and the [seven-holder detector](branch_meter.md) use other records. Their estimates cannot be substituted here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.sky_pair"
.venv/bin/python -B -m "$m.first_curvature"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_sky_pair" "$m.test_first_curvature"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/FirstCurvature.lean)
~~~
