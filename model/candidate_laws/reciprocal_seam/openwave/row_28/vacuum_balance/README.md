# Can a pair tell which vacuum its clock sees?

On the complete Level 1 sphere, observer 1 and its partner 3 compare a detector click at two settings after one local tick. They can infer how much interference survives. Four independent optical pulses predict that loss from the measured response. The computed loss agrees with the declared ground reference and falls below the smallest loss allowed by the tested thermal reference. Both other pairs give the same distinction. [Optical predictions](optical.json) · [All pair outcomes](readings.json) · [Design](DESIGN.md)

A thermal comparison matters for OW-28 because a geodesic receiver at the centre of an ideal de Sitter static patch can infer a horizon radius from temperature. On the standard invariant field branch its inverse temperature in clock units is β = 2πR/c with ℏ = k_B = 1. Assigning one Planck time per record and 1.6309682414 Planck areas to each of 80 cells would give **20.24616 records** for this small-sphere analogue. The calculation tests whether the same pair sees that thermal equilibrium through the declared linear oscillator coupling. The choice of field and evolution matters. Dispersion can break thermality even in a de Sitter description. [Static thermal reference](https://arxiv.org/abs/2005.13952) · [Dispersive comparison](https://arxiv.org/abs/1207.5961)

**OW-28 is Open.** On this channel the direct thermal interpretation of the record clock fails at every positive β up to 21. The model supplies the ground reference. The result gives no physical temperature for Level 202. A geometric horizon, a different field or a different relation between the record clock and the observer's proper time can give other predictions.

## What the two ends compare

The registered primary services give three strict births. The two owners of each agree on one double and one vacancy and on their common service. The index of the service identifies the event. The smaller owner uses the joint echo with its partner at local record n after birth, choosing the two analyser phases 0 and π/2 on separate replicas. At either setting the result is a hit or a miss. The other two pairs each report which of the two charge words they retained. Each combination has probability 1/4. The receipt gives the conditional hit probabilities p and q at every n from 0 through 11 for all four combinations. A joint hit with a given combination has probability p/4 or q/4, with the corresponding miss (1−p)/4 or (1−q)/4. These are calculated Born probabilities. They are neither archived detector shots nor independent draws.

Use the [declared apparatus and calendar](../../../SPEC.md#declared-construction) with zero electric reference before all births, one step per committed local record, and no further matter exchanges. The unmarked target keeps coherence between its charge words. The archived service fixes the support. The [Collider](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/NOTES.md#25-phase-reader) supplies a commissioned coherent echo on that preparation. Both ends have eleven productive records. The choice of analyser requires a calibrated sign and phase. Marking the target word removes the contrast and makes the inference inconclusive.

Set z = (2p−1) + i(2q−1). Its phase Θ gives the response and Γ = −log|z| gives the interference loss. All four spectator combinations agree at the first appointment. At later appointments use the indicated arm 00, where both spectators report the unmoved word. The other arms retain the calculated extra phases. The register of peers and the two detector settings suffice to calculate the comparison.

## The optical prediction after one tick

| Owners | Γ from the optical pulse | Predicted ground Γ | Minimum thermal Γ at β ≤ 21 |
| --- | ---: | ---: | ---: |
| 1 and 3 | 0.004931941 to 0.004932002 | 0.004931968 to 0.004931976 | 0.004932335 |
| 10 and 11 | 0.008146729 to 0.008146791 | 0.008146754 to 0.008146766 | 0.008147127 |
| 25 and 66 | 0.009318431 to 0.009318493 | 0.009318455 to 0.009318470 | 0.009319025 |

The intervals allow 10⁻⁸ absolute error in each conditional hit probability. This is a sensitivity calculation on the computed probabilities. No laboratory precision is assumed. The [calibration](CALIBRATION.md) is retrospective. A calculation using a supplied response and two matched reference banks also separates the alternatives at this precision. [Two-bank check](first.json)

The [independent optical calibration](../optical_area/README.md) uses the signs of actual launch paths and the changes reported at both ends of enrolled seams. For signed seam by face incidence C, the four launches fix the entries of D = diag(h²/A) within 3.084 × 10⁻⁶. With the declared h = 1/3 and A = k/6, each interval permits one integer k between 1 and 240. The [decoder](optical.py) verifies those choices on the other 23 launches. The signed loop records determine the matrix L = CDCᵀ. The response calibration uses no pair interference loss.

For a positive eigenvalue λ of L write φ = 2 asin(√λ/2) and let u be its unit seam eigenvector. On the measured seam s put w = u(s)². Sum over all positive modes. The two predictions for the same echo are

$$
Γ_{ground}(1)=Θ(1)\sum w\tan(φ/2),\qquad
Γ_β(1)=Θ(1)\sum w\tan(φ/2)\coth(βφ/2).
$$

To see this, write the displaced charge as d on the one seam. The seam-local electric factor gives Θ(1) = hd²/(2κ), with the observed phase in the first positive turn. The [mode formula](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/NOTES.md#24-which-variable-the-birth-displaces) gives the coherent displacement weight g = d²w/(2κΩ) with hΩ = sin φ. Its ground contribution to Γ(1) is g(1−cos φ), giving the first formula. A centred Gaussian in equilibrium for positive frequencies φ has variance multiplier 1+2/(exp(βφ)−1), giving the second. Thus the measured phase cancels an unknown common action unit. The relation uses the seam-local factor, the branch with no phase wrap and one free step. An arbitrary linear phase or a different step scale invalidates this calibration.

A probability error ε moves z by less than 3ε. Bound Γ by replacing |z| by |z| ± 3ε and the phase error by 6ε/|z|. The optical code pads each calculated sum by 10⁻¹⁰. This is numerical padding, without a formal roundoff proof. All weights are nonnegative and coth decreases on the positive ray. [Lean theorem calibrated](Balance.lean) sums the line bounds, using the β = 21 weights as the minimum and the ratio of thermal multipliers as each factor. Imposing β = 20.24616 in place of the ground gives loss outside the ground interval on all three pairs. Changing h to 1/4 without repeating the optical survey also misses the ground prediction. Recalibrating the clock and couplings is a separate experiment.

## A test without the surveyed line strengths

The [nine-record calculation](measure.py) allows every finite oscillator spectrum in the band 0 < φ ≤ π/3 from the [area step](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean). Its cost is sensitivity to rounding. It allows an unknown linear phase and uses only the pair probabilities. For oscillator weights g ≥ 0 and equilibrium multipliers t ≥ 1,

$$
Γ_n=\sum g t(1-\cos nφ),\qquad Θ_n=nθ+\sum g\sin nφ .
$$

Form Fₙ by adding the second difference of Γ and i times that of Θ. Continue Γ evenly and Θ oddly through zero. Then

$$
F_n=\sum(a e^{-inφ}+b e^{inφ}),\quad
a=g(1-\cos φ)(t+1),\quad b=g(1-\cos φ)(t-1).
$$

Here C₀ = Re F₀ = Σ(a+b) bounds the absolute second phase difference. The data give C₀ < 0.02, so the principal argument of the differenced phase is unambiguous. C₁ = Re F₁ = Σ(a+b)cos φ. In the ground b = 0. Under thermal balance b/(a+b) = 1/(1+exp(βφ)) wherever the weight is positive.

Use the degree-eight Fourier polynomial W(x) = T₈(sin((x−π/6)/2)/sin(π/12))², with T₈ the Chebyshev polynomial. If W(x) = Σ dₙ exp(−inx), then S = Σ dₙ Fₙ = Σ(a W(φ)+b W(−φ)). These coefficients follow from 17 equally spaced evaluations. Each Fₙ through n = 8 uses recorded probabilities through n = 9. On the positive band W ≤ 1, so the ground requires S ≤ C₀.

If cos φ < 24/25 then φ > π/12. Throughout [π/12, π/3], W(−φ)/(1+exp(21φ)) exceeds 10. For this bound set y = sin((φ+π/6)/2)/sin(π/12) > 1. The logarithm of W(−φ) is 2 log cosh(8 acosh y), increasing and concave in y. Its derivative at y = cosh u is 16 tanh(8u)/sinh u, decreasing since 16 tanh u ≤ sinh(16u). The function y is concave and subtracting log(1+exp(21φ)) preserves concavity. The endpoint ratios are 3640.86 and 25.24 rounded down. The minimum therefore exceeds 10. Since cos φ ≥ 1/2, this gives

$$
S\ge 20(0.96 C₀-C₁)
$$

on the thermal branch. Lines with cos φ ≥ 0.96 have nonpositive right-hand contribution. [Lean](Balance.lean) checks the weighted inequality from the stated band and gain, its sum, the ground bound and the interval rejection. It takes the trigonometric estimates and the instrument equations as inputs.

| Owners | S | Thermal lower bound | S under the imposed thermal law |
| --- | ---: | ---: | ---: |
| 1 and 3 | 0.00405646 | 0.04597643 | 18.10419 |
| 10 and 11 | 0.00746702 | 0.08416289 | 28.14138 |
| 25 and 66 | 0.01085065 | 0.10621613 | 20.29014 |

For |z| ≥ v > 6ε, the logarithm changes by at most 6ε/v along the perturbation, so every F error is at most 24ε/v. The sum of absolute filter coefficients is about 3.07 × 10¹³. At ε = 10⁻²⁵ the error in S is below 8 × 10⁻¹¹. At 10⁻⁸ this test is inconclusive. The calculation uses 72 decimal places and compares the filter with the direct positive sum. The ordinary Collider step and Gram calculation check the probabilities to 10⁻¹¹, insufficient alone for the fine filter. Reversing the quadrature sign rejects the ground bound. The changed step at h = 1/4 also excludes the tested thermal band on each pair. This distinction follows from the chosen reference and survives that change of dynamics.

## What the test leaves open

A local echo can test the equilibrium assignment of a specified reference against a specified clock. A ground reference for the free step need not describe a thermal observer of a reconstructed spacetime. An alternative could use a different stationary algebra, a calibrated modular clock or a different effective field. The result excludes only the stated joint assumptions. The fixed Level 202 scale would require β = √(20·4²⁰² πP) on the same calibration, far beyond the tested interval. The [horizon implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32) needs the physical area of that same observer’s horizon, the de Sitter branch and matched proper-clock units. These readings supply none of those identifications. An independent shell area and clock comparison on that branch could test the inferred Λ without waiting for an acceleration measurement. [Row 28](../../solutions/row_28.md)

## Reproduction

The [design](DESIGN.md) gives the release digest and prior knowledge. The [receipt](readings.json) binds the archive, Collider code and strict kernel. From RER with the sibling Collider checkout, Python with NumPy, SciPy, mpmath, SymPy and pytest, Node and the project Lean environment, run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/vacuum_balance
python3 -B "$d/measure.py"
python3 -B "$d/first.py"
python3 -B "$d/optical.py"
python3 -B -m pytest -q "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Balance.lean")
~~~

The commands preserve the receipts. Explicit `--write` creates a missing receipt only.
