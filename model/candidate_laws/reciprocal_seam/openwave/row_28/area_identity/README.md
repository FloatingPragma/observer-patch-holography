# Can observers use light to calibrate the proper area?

**Two optical areas and two stationary clock readings suffice on the stated vacuum branch.** The physical area per cell can then be tested without assuming its value. We checked a candidate for that measurement on the complete Level 3 sphere. A larger cap gives a *smaller* inferred proper area at the same centre. The reversal survives five percent error on each response. It excludes one way of identifying the aperture and clock.

[Design](DESIGN.md) · [Recorded intervals](response.json) · [Reconstruction](compare.py) · [Finite proof](Area.lean) · [Controls](test_compare.py)

## Eliminate the proper-area conversion

A central observer times light travelling tangentially over short surveyed arcs of a supported shell. Let O denote the area in this optical metric, with the central durations converted to lengths by c. Let q be the ratio of stationary shell time to centre time between corresponding signals. All signals need calibrated paths and delays. In a static metric without shift, null propagation along a directed tangent of proper length dℓ satisfies dℓ = q c dt. Both transverse lengths pick up q. For constant lapse on the shell the proper area is S = q² O. The optical area must be measured in the *centre's* time. Local proper clocks would give a different conversion.

On the [round four-dimensional static vacuum branch](../static_cap/README.md) let B be the horizon area. Then

    q² = 1 − S/B,       q²(1 + O/B) = 1,       Λ = 12π(1 − q²)/(q² O).

One calibrated pair (O,q) with O positive suffices. Even when the rate instrument reads Q = g q at unknown positive common gain, take two shells with O₁ < O₂. Elimination gives

    Λ/(12π) = (Q₁² − Q₂²)/(O₂ Q₂² − O₁ Q₁²).

The denominator is strictly positive even for flat geometry. [Area.lean](Area.lean) proves the conversion, gain cancellation and sign. To see what could be measured, a horizon B with O₁ = B/4 and O₂ = B gives q₁² = 4/5 and q₂² = 1/2. The ratio of the squared readings is 8/5. A horizon of area 4B would give 20/17 on the same optical survey. Flat geometry gives one.

If the areas are calibrated in Planck areas, the inferred B divided by the [fixed census](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L17-L54) tests 1.6309682414 on the supplied Level 202 branch. Identifying all cells as an equal partition of this horizon would make the ratio the area per cell. The [coupling argument](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4278-L4289) could also calibrate a cell from an independent shared entropy density and ordinary coupling. The [six-class construction](../../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L4225-L4247) takes that density as an input.

## What can the cap observers agree on?

Use the same three groups as in the [cap displacement comparison](../static_cap/PRIMARY.md), centred on the pentagon and two regular sites. Each compares six concentric patches. On each patch fix the total magnetic flux. The observer of that patch compares the cost of shifting flux among its faces with the cost on a flat disk of equal counted area. Use the same tapered dipole u on each group’s measured angular ordering as in the earlier calculation. The chart, angular ordering, field ground reference, detector profiles and disk are supplied. These are numerical responses on that instrument. No thermal clock, physical survey or radial propagation is assumed in their acquisition.

The observable here is the **inverse** of the modular energy quadratic form in the direction u. If the cost of a shift d is dᵀ K d / 2, the observer can obtain this inverse response as the supremum of 2 u·d − dᵀ K d over the allowed shifts. A direction of infinite cost gives zero inverse response. This permits a comparison even on the large caps for which an ordinary displacement need not have finite cost.

We corrected the flat reference for the auxiliary inverse readings in the [earlier receipt](../static_cap/receipt.json). The original displacement comparison is unaffected. Write wᵢ = aᵢ/(2π tᵢ) for the inverse disk stiffness from face area aᵢ and disk light weight tᵢ. The total-flux condition Σdᵢ = 0 applies to both preparations. A constant added to u cannot affect the result. [Completing the square](Area.lean) gives

    m = Σ wᵢ uᵢ / Σ wᵢ,       dᵢ = wᵢ(uᵢ − m),       D = Σ wᵢ(uᵢ − m)².

Using just the arithmetic mean in D would miss the constraint when the weights vary. An independent linear solve on the differences from the last face checks D on every cap. The correction multiplies the registered ratio by at most 1.007713.

Divide the measured inverse response by D to obtain Q. In the [Collider reduction](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/caps.py#L197-L206), each mode contributes x²/(cos θ · ε), with x its probe coefficient and ε = 2 log((1 + cos θ)/sin θ). For sin θ below 10⁻¹⁰ this lies between zero and x²/45. Include that whole interval, round outward and add one millionth on either side. These bounds account for the unresolved contribution given the computed decomposition. Floating point eigenspaces and the transfer to a physical clock have no certified error here.

## A comparison independent of the area and clock units

The proposed reading is that O is proportional to counted cap share s and Q is proportional to q. Then s Q² must increase with s. At centre `generic_1` two of the six caps give

| Nominal cap | Counted share s | Inverse response Q |
|---|---:|---:|
| 0.5 | 1938/3840 | 0.735480–0.737435 |
| 0.7 | 2788/3840 | 0.546101–0.550092 |

The first s Q² is **at least 1.24260 times** the second. [The finite comparison](Area.lean) persists even if the smaller cap's lower bound falls by 5% and the larger cap's upper bound rises by 5%.

We also tested taking s as proportional to **proper** area. Write b for the unknown area scale divided by B. Each centre may have its own gain g. At fixed b every cap's interval for g² must intersect the others at its centre. On the optical reading use Q²(1 + b s). On the proper reading use Q²/(1 − b s) with positive denominator. Cross multiplication gives linear constraints on b. We intersected them exactly for the rounded readings and searched for the first extra relative allowance in parts per million that permits agreement. At allowance e, expand each interval [l,h] to [(1−e)l,(1+e)h].

| Six caps at each of three centres | Registered | All offers enabled |
|---|---:|---:|
| Any optical scale | 7.0368% | 7.2617% |
| Any proper scale | 3.1835% | 2.1339% |
| Counted proper share of the horizon, b = 1 | 4.0888% | 2.1997% |
| Flat, b = 0 | 25.1555% | 25.3007% |

The apparent response is much closer to the horizon-share profile than to a constant. Allowing 5% per response on registered enrollment admits proper b from about 0.89645 to 1.01514. That allowance is a sensitivity check. The receipt gives constraints for each centre separately. Planted proper and optical examples recover the two distinct area scales exactly, and flat data return zero curvature.

**Scope.** The two-cap reversal rules out the optical identification on this instrument within the stated intervals. The inverse response is a susceptibility of the prepared reference. Interpreting it as a proper clock ratio and the counted aperture as a surveyed sphere still requires evidence. No finite-size bound transfers the result to Level 202. No absolute proper area or cosmological constant has been inferred here.

## Reproduction

The release is `20261203-electric-seams-v1`, seed 2026120113. The mounted Level 3 manifest SHA-256 is `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The acquisition checked the archived NPZ against the repository copy. With the sibling Collider checkout and the research Python environment, run from the RER root

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.area_identity
python3 -B -m "$p.compare"
python3 -B -m unittest "$p.test_compare"
(cd Lean && lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/area_identity/Area.lean)
~~~

Use `--archive` with the path to the mounted Level 3 directory to repeat the manifest and byte comparison.
