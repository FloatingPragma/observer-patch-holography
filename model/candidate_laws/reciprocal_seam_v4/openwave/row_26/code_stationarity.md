# Which Einstein premises do the records already meet?

**A record balance is proved at the native reference.** It survives a check using exchange signs alone on the inherited six-owner experiment. The open question is what geometric reading that balance predicts. A separate test at observer 481 shows why assigning an area independently to each local communication capacity can fail even with a free choice of proper-volume rules.

[Physical hypotheses G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L252-L293) · [Premise table](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4132-L4155) · [Finite bound](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175) · [Saturation and stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53)

## 1 and 2a · A positive result before release

The [primary operations and bookings](../../SPEC.md#what-stays-fixed) remain available in v4. Use the [six-owner receipt](../../../reciprocal_seam/openwave/row_26/rim_capacity/receipt.json) and its [conditional preparation](../../../reciprocal_seam/openwave/row_26/rim_capacity/README.md#weigh-the-material-already-at-the-two-guards). This is a reanalysis of the inherited instrument. It involves no free v4 motion. Release `20261203-electric-seams-v1`, Level 202, manifest SHA-256 at radius 3,000 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` and at radius 7,904 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

At the cut after five contacts, exterior receivers 1597173359 and 1597173373 compare stocks with guards 1597173357 and 1597173370. The twelve openings have dᵢ = 1, 5 or 25 distinguishable exterior completions and ordinary probabilities pᵢ★ = dᵢ/132. Keeping the same refinements, for any probabilities on those openings,

    H(p) + Σ pᵢ ln dᵢ = ln 132 − D(p ‖ p★).

This proves stationarity at p★ in all eleven directions of probability transfer. The [4/8/4 example](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3709-L3731) is another instance of this result.

**Check without an assigned energy.** On fresh copies take P to be the sum of the odd-exchange probabilities on the six guard bonds. Under the stated uniform single refinements a single guard agrees with a neighbouring single with probability 1/5. An extreme guard cannot agree. The odd probabilities are 2/5 and 1/2 respectively. If e guards are extreme,

    P = 12/5 + 3e/10,          d = 5^(2−e).
    δ⟨ln d⟩ = −(10 ln 5/3) δ⟨P⟩.

The [exact check](test_guard_signs.py) tests all eleven transfers against the deposited multiplicities. Raising birth-sign agreement from 6/11 to 25/44 while keeping the conditional opening distributions gives Δ⟨P⟩ = 1/880 and hence Δ⟨ln d⟩ = −ln(5)/264. Keeping only interior bonds gives different scores for openings with equal d. The odd rates are inferred from the calibrated swap and the conditional preparations. No independently operated gravitational detector is assumed.

[Two exterior receivers](guard_pilot.md) predict the same entropy slope from a binary current reading. Their independent spatial control tests which further calibration is needed.

**The remaining geometric test on these twelve openings.** Record independent proper areas Aᵢ and volumes Vᵢ at the same cut with the same boundary convention. In the linear expectation model stationarity at fixed volume is equivalent to

    ln dᵢ − η Aᵢ = constant + λ Vᵢ

for common η fixed by the ordinary calibration and a multiplier λ. Indeed the left side must annihilate every variation perpendicular to both the constant vector and V. At equal volume this predicts η δ⟨A⟩ = −(10 ln 5/3) δ⟨P⟩. This is a test of the area premise. The same score cannot serve both as the definition of area and as its independent verification.

## 2a · Four first variations at observer 481

[Calculation](code_stationarity.py) · [Calibrated rates](code_stationarity.json) · [Checks](test_code_stationarity.py) · [Linear implication in Lean](CodeStationarity.lean)

Use a **different** Level 4 experiment, the path 291–290–481–483–480, seed 2026120113, same release, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups with a supplied stationary reference. On separate trials 481 reads colour and then reads again after 2, 7, 9, 10, 11, 13, 14, 18 or 19 continuing records. Include every initial outcome and the measurement disturbance. Use the [ten stationary line calibrations](history_entropy.md) to recover four entropy slopes from these same nine return probabilities and normalization.

Let H₅,H₄,H₃,H₂ be the entropies of the joint colour registers on the full path, the last four, the middle three, and 481–483 respectively, at launch. Use the common support and a complete eigenbasis of each reference marginal, including multiplicity. The first derivative of that outcome entropy is the modular reading tr(δρ K) with K the negative logarithm of the marginal on its support. It also equals the derivative of its von Neumann entropy there. This identification is local to the reference. The decoder infers the slopes via the supplied preparation family, without a joint read on the trial.

For the calibrated sweep F take the plane average specified by the [reference](overlap_reference.md). In the plane use the positive weight I + Re(q Fⁿ), with Re denoting the Hermitian part, and normalize. Use the difference from the reference as the tangent. The reference is strictly positive on this common support, so arbitrarily small signed combinations are available. The four simulated slope rows in nats are

| n, q | H₅′ | H₄′ | H₃′ | H₂′ |
|---|---:|---:|---:|---:|
| 1, 1 | .05164409 | −.09387658 | −.09909362 | −.04954681 |
| 2, 1 | .14368645 | .03339049 | .00593854 | .00760688 |
| 3, 1 | .31478769 | .02081539 | −.03946994 | −.02500529 |
| 5, i | .25173210 | .07550090 | .04858398 | .02994620 |

**Resolution.** The largest sum of absolute nonconstant decoding coefficients is below 35. With 10⁻⁶ absolute error per measured return on both arms allow .000072 per entry, including .000002 for numerical and calibration errors. This specifies required precision. The inverse of the deposited table has Frobenius norm below 240 by rational arithmetic. The smallest singular value of the true table therefore exceeds 1/240 − 4 × .000072. All four slopes can vary independently. Forgetting the delay labels leaves rank one. A separate centred difference of the four entropies agrees with the decoder on all four directions.

## 2b · Can the same observations meet G2 and G4?

For this test suppose the five and three registers represent two nested proper balls about the same event in one rest direction. Test their first variations at the common reference. Allow **any two differentiable proper-volume rules** V₅,V₃ on these four directions. Require that all directions in their common derivative kernel are admitted fixed-volume variations. Regular joint level sets suffice. Require a common vacuum subtraction with no extra varying register, and the exact leading regional comparison on these variations. Finite errors are considered below.

For the [pulse code](phase_capacity.md), χ₅ = ln 3 + H₄ − H₅ and χ₃ = ln 3 + H₂ − H₃, using 291 and 290 respectively as senders. Use the notation h = (H₅′,H₃′), r = (H₄′,H₂′), so χ′ = r−h. Let C be the derivative of the two area scores ηA with respect to the two code readings. Offsets disappear. A model using only these codes predicts the following slopes on the joint fixed-volume kernel.

* G4 gives S = h + C(r−h) = 0.
* The [leading G2 comparison](nested_stress.md#2b--test-the-leading-regional-normalization) gives h₅ − k h₃ = 0 with k = (ℓ₅/ℓ₃)⁴ > 0 for the volume-equivalent radii and the same stress.

**A necessary condition independent of either volume rule is**

    (1,−k) C = 0.

To see this, the two rows of S are independent because h and r are independent and the two coefficient blocks I−C and C sum to I. The joint fixed-volume kernel has dimension at least two. G4 places it inside the two-dimensional kernel of S, hence they coincide. For any desired χ′ choose h = −Cχ′ and r = h+χ′. Full rank gives this direction and S vanishes there. Now G2 requires (1,−k) Cχ′ = 0 for every χ′. Conversely that row condition makes G2's ratio automatic on the kernel of S. This is sufficiency for the **ratio alone**. A physical volume rule still has to produce that kernel, and independent material stress still has to give the normalization.

In particular if each area depends only on its own code with nonzero local gain, C is diagonal and fails. The [Lean proof](CodeStationarity.lean) proves the separate-volume version by selecting the entropy direction (1, 1−1/c₅, 0, 0) in table order. It assumes the measured rank, the two nonzero gains and stationarity at each fixed volume. This conflict is about the specified code, entropy register and common leading stress. The six-owner completion count above is a different measurement.

**A finite margin for independent gains.** Normalize the two rows of S by √[(1−cᵢ)²+cᵢ²] and the common-stress difference by √(1+k²). In entropy coordinates the first two rows are orthogonal. If cᵢ ≥ 1/2 then the sum of squared projections of the third unit row on these two is at most 1/2. Thus the smallest eigenvalue of their three-row Gram matrix is at least 1−1/√2. Their smallest singular value exceeds .54. The row space in entropy coordinates has dimension three and intersects the image of the joint volume kernel in a nonzero vector. Normalize its preimage to unit Euclidean length in the four preparation coefficients. The combined Euclidean residual in the three normalized comparisons there exceeds

    .54 (1/240 − 4 × .000072) > .00209 nats per unit variation.

This bound is conditional on the stated rate and calibration tolerances. A comparison at finite radii must include variations of stress across the region, geometric association errors and all other corrections. They may exceed this bound. The test makes no claim about a sequence of shrinking balls.

**A surviving possibility.** Both areas could respond to one common comparison of the records. In the class of differentiable functions of the two code readings, the allowed first derivatives have the form

    η A₅′ = k (a χ₅′ + b χ₃′),      η A₃′ = a χ₅′ + b χ₃′.

This predicts proportional area responses for every admitted change in this family. An independent geometric survey must supply the radii and area slopes. Choosing the coefficients from a desired force, or defining volume by S, would put the answer into the calibration. A model where area also uses other records needs its own test. No change of the repair law follows from this exclusion.

## What the proof would buy

The objective is to establish the [three matched regional estimates](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159-L1195). The finite theorem propagates their errors to the Einstein relation. A direct microscopic observation of the final gravitational effect is unnecessary if the implication reaches the full named comparison.

* G1 needs common events, regions, clocks and geometry. The independently calibrated fixed-volume **geometric** area variation is a distinct estimate from entropy stationarity.
* G2 and G3 need the measured modular slope to equal the normalized material stress and the same material dynamics to conserve it. [Field transport](crossing_action.md) and [work readouts](probe_work.md) give components of this test. A common ratio alone leaves the magnitude undetermined.
* G4 needs the calibrated proper-area interpretation of the stationarity balance. G5 and G6 require controlled directional and scale errors and one coupling and vacuum convention for the admitted sources.

OW-26 then needs an independently normalized attractive inverse-square response. OW-27 needs a light bearing and clock shift or propagation delay in that geometry. The [spherical reduction](directions.md) and [exterior implications](../row_27/exterior.md) identify the additional symmetry, boundary, probe and light premises. OW-19 also needs an independently predicted excess source, amount and profile for the galaxy comparison. None of the three grades changes here.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.code_stationarity"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_code_stationarity" "$p.test_guard_signs"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/CodeStationarity.lean)
~~~
