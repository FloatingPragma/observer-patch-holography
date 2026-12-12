# One electric loop reads the area of the whole closed chart

[An independent response measurement](gain/README.md) attains the predicted maximum on three local rims. The [clock comparison](gain/LINES.md) tests which phase or modular frequencies could realize a rate with that value.

**Observer 0 can recover all 320 owner contributions on Level 2, including three owners whose home records never reach it.** A unit circulation on one six-sided face and 187 scalar readings suffice in exact arithmetic. The area returned by this comparison is 160 in face units. A control removing 1½ units elsewhere gives the same first three readings and then returns 158½. The reading is sensitive to the area rule.

For the [two calibrated Level 202 circuits](../quantum_words/README.md), the first eight mean readings alone put a lower bound of **91.8995** on the total in the same units. On the full closed construction a finite identity fixes the response even beyond the sampled windows. With N = 20 × 4²⁰² supplied, the predicted missing fraction of a single unit loop is **2/N ≈ 2.42037 × 10⁻¹²³**. The measurement concerns the declared carrier. Establishing that fraction as the physical lapse deficit of the same observer is open.

[Exact replay](read.py) · [Receipts](record.json) · [Scalar checks in Lean](Loop.lean) · [Tests](test_loop.py) · [Static horizon proof](../static_cap/README.md)

## What the observers measure

The complete-sphere [c2 comparison](../../../SPEC.md#declared-construction) uses the [face chart of the receiver's enrolled component](../../row_29/forced_step/forced_step.py). Merge the original faces across every gateway that is no seam of this component. Even gateways entirely outside it are merged. A face's weight is the number of original corners assigned to it divided by six. Edges with the same face on both sides have zero incidence. Thus the incidence matrix C with seams as rows and faces as columns is that of a connected dual graph. Indeed the original dual is connected, and contracting edges preserves connectedness. Its only null vectors on the face side are constants. The area sum W is three corners per owner divided by six, including owners with no enrolled route to the receiver.

Each observer on a selected rim compares outgoing electric flux with a parked copy. The peer reads the negative value. Sum with the orientation of the loop, divide by launch strength, and communicate the scalar to observer 0. A source that circulates a charge and returns it delivers a multiple of the same loop without changing any final site charge. A calibrated field impulse gives the same free difference. On Level 2 the experiment uses the latter commissioned preparation. The Level 202 [earlier launches](../central_capacity/README.md) implement actual dressed exchanges in the simulation. No physical clock duration is assumed.

Write A for the diagonal of positive weights, h = 1/3 and K = C A⁻¹ Cᵀ. For a chosen face weighting u the launch is x = C u. The field comparison begins at electric difference x and zero magnetic difference. Denote the electric differences by Eₙ. The same registered step gives

    E₀ = x,   E₁ = x − M x,   Eₙ₊₂ = (2I−M)Eₙ₊₁ − Eₙ,   M = K/9.

Only xᵀEₙ is needed. These numbers are triangular combinations of the moments mⱼ = xᵀ Mʲ x with leading coefficient (−1)ⁿ. Recover them by substitution.

## The missing fraction

Let K⁺ act by reciprocal eigenvalue on positive modes and by zero on the kernel. Since K is positive semidefinite and has range equal to that of C, a solution z to K z = x exists. Every solution gives the same scalar J = xᵀz = xᵀ K⁺ x. Now C(A⁻¹ Cᵀ z − u) = 0, so A⁻¹ Cᵀ z = u + t 1 for some scalar t. Summing Cᵀ z over faces gives zero. Consequently

    t = −(Σ Aᵢ uᵢ)/W,     J = Σ Aᵢ uᵢ² − (Σ Aᵢ uᵢ)²/W.

This uses only the constant null vector on the face side. It needs no assumption that K describes a physical spatial Laplacian. In particular for an indicator of a patch of weight a, J = a(1−a/W). For two opposite unit loops the signed weight is zero, J = 2 at every W. Adding them with equal signs instead gives J = 2−4/W. The same chart can be informative or completely insensitive in this scalar according to how the source is prepared.

**Finite recovery.** A polynomial P of degree d annihilating all positive modes of M exists with P(0) nonzero. One choice uses the characteristic polynomial of Cᵀ C A⁻¹/9 with the single zero root removed. This has the nonzero eigenvalues of M, since exchanging the order of two rectangular factors preserves the nonzero spectrum. A return record through 2d suffices to verify a proposed certificate independently of the chart. For coefficients pᵢ in increasing degree order check

    Σ pᵢ pⱼ mᵢ₊ⱼ = 0,      J = −(Σⱼ≥₁ pⱼ mⱼ₋₁)/(9 p₀).

The first sum is the squared norm of P(M)x. Its vanishing gives the second equation by evaluating on each positive eigenvalue seen by x. One can obtain the coefficients from the record alone by finding a null vector with first coordinate one in the moment matrix. The calculation proposes them from the chart for speed and verifies the norm and the response with the scalar record. This is an exact model calculation. Near-zero residuals need their own stability analysis.

## What the records decide

* On the complete Level 2 release the rim passes through owners 0, 64, 67, 66, 1 and 3. The degree-93 certificate closes on the 187 readings from launch through comparison 186. It gives J = 159/160 and W = 160. The [sharp journal](../sealed_loads/README.md) has only 317 entries. In the changed-weight control subtract the equivalent of three owners from the largest other face while keeping the chart and launch fixed. J changes to 315/317. This control tests sensitivity to omitted area. It makes no claim about where the individual inaccessible owners sit. The receipt includes a digest of each complete rational trace, regenerated from the archived wiring.
* On Level 202 observer 0 is 1597151118 on the right loop. The left loop includes 1597151106. The [survey](../quantum_words/survey.py) covers 95 faces out to depth four from the launch pair. A power n in the scalar response uses at most n+1 transitions between faces including the launch and readout contractions. Exiting this aperture and returning takes at least ten. The replay verifies all nine available signed returns against the stored simulated means at their stated billionth divisions. All 378 surveyed owners have an enrolled path to observer 0 within this survey. Every retained boundary seam on the surveyed faces therefore belongs to the same component on every completion. No assumption about distant enrollment is needed for this prefix.
* The first eight exact values alone give m₀ through m₇. For any test z, 2xᵀz − zᵀMz ≤ 9J by positivity of the residual about M⁺x. Restrict z to combinations of x through M³x. With Gᵢⱼ = mᵢ₊ⱼ₊₁ and vᵢ = mᵢ for i,j = 0 through 3, the maximum is vᵀ G⁻¹ v. Substitution in the formula for J gives W ≥ 87.5274 for the right loop alone and W ≥ 91.8995 for the equal pair. These are bounds on the exact simulated means. The decimal readings check the replay, without supplying a noise margin on experimental inversion.

## Which premise would identify the horizon?

Let U convert one face unit to proper area, independently of the cosmological prediction. On the proposed calibration U = 2 P★ ℓP². Suppose the **same observer** can survey a supported spherical shell of proper area U a. Compare the square q² of its proper clock rate relative to the centre. On a qualified static de Sitter vacuum branch the [shell theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L97-L118) reads U a = B(1−q²) for horizon area B. The [finite implication](Loop.lean) then gives

    q² = J/a   ⇔   B = U W.

The left side is a comparison of two different instruments. For a survey and launch each covering a quarter of the nominated area the predicted q² is 3/4. A physical horizon four times as large predicts 15/16 while the carrier response stays fixed. At unit launch weight the required deficit is far below the [calibrated local hand resolution](../lapse_line/README.md). A proof tying the two instruments to one physical response could suffice. Identifying the modular energy ratio by decree would put the required answer in the hypothesis. In particular a patch and its complement give opposite launches with identical scalar returns. They require different q² unless they have equal area. Which physical shell and which side must be established independently.

The total area enters through the registered weight and merge rule. This result supplies neither an independent selection of Level 202 nor the geometric attachment. It gives a finite prediction for a shared electric comparison, even when the complete Level 202 record is too long to take.

## Replay

Release `20261203-electric-seams-v1`. The Level 2 archive at seed 2026120113 is checked against manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The two-cut receipt carries manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` at radius 3,000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` at radius 7,904. Run from RER with the research Python environment.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/operational_endpoint
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Loop.lean")
~~~
