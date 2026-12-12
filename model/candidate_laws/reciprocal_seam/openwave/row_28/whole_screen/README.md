# How much of a connected surface do the launches cover?

[One transfer and the inverse rim return](../integral_area/README.md) fix the total even with arbitrary positive region weights when every port compares two individual regions. The collective port below shows why that hypothesis matters.

**Four inverse electric readings give one area fraction with no common gain, if three launches probe disjoint regions and one illuminates its region uniformly.** The regions need not cover the surface. Even without uniform illumination the ratio is a lower bound. If three bounds sum to one, the launches cover the whole surface and all three profiles are uniform. This is a theorem about a specified surface response. The choice of physical surface matters.

Observer 0's [three Level 2 returns](../redistribution/README.md) give the fractions 1/192, 1/160 and 7/160 in the c2 chart. The [Level 202 survey](../redistribution/local/README.md) identifies the analogous incident circuits 1, 2 and 5 with weights 1, 1 and 5. Their predicted fractions are 1/W, 1/W and 5/W, where the supplied chart gives W = 10 × 4²⁰². Only local early comparisons were taken there. A finite [late readout](../reachable/boundary/age/README.md) is possible in the model with completed calibration and exact means.

[Code](read.py) · [Receipt](record.json) · [Tests](test_whole.py) · [Lean scalar identities](Whole.lean)

## What it takes to transfer a fraction

Let a proposed realization have positive area weights G and a linear difference instrument D with only constants in its kernel. Its free generator on the measured ports is K = D G⁻¹ Dᵀ. A mask f produces launch Df. Assume that observer readouts recover the inverse quadratic response on these launches. For a finite surface of total weight B and weighted average E,

    (Df)ᵀ K⁺ (Dh) = B [E(fh) − E(f) E(h)].

Indeed solving Kz = Dh gives G⁻¹Dᵀz − h constant. Multiplying by the weights and summing fixes that constant at −E(h). This applies directly to the [registered winding comparison](../operational_endpoint/README.md). To infer a proper fraction requires G proportional to proper area on the proposed surface with one common conversion. Its value is unnecessary.

Let Mᵢⱼ be the measured response with receiver i and source j. Permit a different nonzero multiplier for each row and each column, including signs. Each site must use the same profile to read and launch up to gain. Write μᵢ = E(fᵢ), νᵢ = E(fᵢ²). Assume three disjoint supports with nonzero means. Then E(fᵢ fⱼ) = 0 for i ≠ j. For distinct i,j,k define

    a = Mᵢⱼ Mₖᵢ,     b = Mᵢᵢ Mₖⱼ,     a/(a−b) = μᵢ²/νᵢ.

The products contain identical gain factors, which cancel. Cauchy–Schwarz applied to the mask and its support indicator bounds the result by the support's area fraction, with equality precisely for constant illumination on that support. The other two masks may be nonuniform. If three inferred fractions sum to one, disjointness forces all bounds to be tight and the unused area to be zero. Even two perfectly flat probes do not generally suffice with unknown gains. The tests give identical two-by-two readings for support fractions (1/4,1/4) and (1/2,1/10) after rescaling.

A simpler coverage argument applies to any number of masks. If the sum of their launches vanishes, their profiles sum to a constant. With nonnegative profiles and a nonzero launch this constant is positive everywhere. No part of that connected surface can then be dark to every profile. This argument alone puts no bound on overlapping area.

## Why assigning the complement is insufficient

Combine the first two Level 2 faces with all remaining faces. The three ratios are 1/192, 1/160 and 949/960, summing exactly to one. The third launch is also the negative sum of the first two, since C1 = 0. That electrical identity checks neither independent disjointness of the third physical preparation nor whether its support is the physical complement. Even perfect recovery of the delay and signed chart share cannot detect adding a constant to a launch profile.

Here is a counterfamily on the larger class of **finite reciprocal difference instruments**. It preserves the whole original time response, including every signed reading on every old port. Give a new region any weight t > 0 with 1/W + 1/t < 9. With p the vector of old weight fractions, set

    G' = diag(A,t),       D' = [ C     0 ]     f' = [ f    ]
                               [ pᵀ   −1 ]          [ pᵀf  ].

Only constants are in the new kernel. The last row compares the old weighted mean with the extra region, a collective comparison. Now D'f' = (Cf,0) and

    D' G'⁻¹ D'ᵀ = diag(C A⁻¹ Cᵀ, 1/W + 1/t).

The off-diagonal vanishes because C1 = 0. The added mode is stable. The old launches, all their free evolutions and their sums have zero extra component, so even an adaptive sequence of the old winding tests is unchanged. Every formerly disjoint positive mask extends by its own mean on the extra area. They now overlap there. Equivalently subtract the mean everywhere, and each launch has a signed profile confined to the old part. This explains why overlap or sign restrictions must be established for the physical probes independently. The example adds a mean comparison beyond c2. It is neither an alternative enrollment of the registered sphere nor a construction of a different spacetime.

The replay verifies the block identities on all 94 face columns and 409 ports at Level 2 with t = 160, doubling the assigned weight. It also tests a distinguishing comparison. Start with zero electric field and one unit of magnetic flux on the unit face 1. Return that flux uniformly over **the entire allowed complement**, the minimum quadratic cost at this constraint. On seam 0 to 64 the oriented first electric change is

    [1 + 1/(B−1)] / 3.

For B = 160 this gives 160/477. For B = 320 it gives 320/957, a difference of 160/152163. Restricting the compensation to the old chart gives the first answer in both realizations. The comparison would require an independently established ability to optimize over the entire proposed physical complement. The commissioned chart optimum cannot certify that domain.

## Remaining geometric premise

For the [observed-sphere implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L28-L54), one uniformly illuminated physical aperture with independently calibrated proper area S and two disjoint auxiliary probes would suffice **if** this reciprocal response is induced by proper area on the same observer's vacuum horizon. Its area would be S divided by the inferred fraction. The result eliminates a need to survey the remote complement or assume a common electronic gain. It does not choose that surface over an interior shell or fix S. The [stationary-shell ambiguity](../horizon_identity/README.md#which-datum-would-identify-the-horizon) persists on measurements confined to one intrinsic surface.

From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/whole_screen
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.whole_screen.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Whole.lean")
~~~

The code reuses the published inverse readings and checks the complete archive and both survey manifest references for release 20261203-electric-seams-v1. The ratio, enlargement and compensation trials are exact model calculations. Lean checks gain elimination, the flat profile identity, coverage from three bounds and covariance invariance. The operator proof is given above.
