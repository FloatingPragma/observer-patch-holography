# Measuring field work by delaying a round trip

**A charge comes back to its original holder. What did it leave behind?** The holders compare three experiments. Leave it at home, send it out and back, or delay the same trip by one record. The phase around these three alternatives measures the conserved quadratic price of the field displacement. On this calibrated reader the first trip also gives the electric coefficient 1/108. A different charge on a third link then predicts a price of 44/1215.

**[A check using electric readings alone](ELECTRIC.md)** With χ calibrated separately, two sharp returns predict the field response and fluctuations for a specified preparation. Three sets of electric records test this preparation. A different input passes the first two stops and fails the third.

[Terminal comparisons](meter.json) · [Collider replay](meter.py) · [Effective action](ACTION.md) · [Three face coefficients](geometry.json) · [Independent checks](test_influence.py) · [Lean algebra](Work.lean)

## The preparation

Take Level 1, release `20261203-electric-seams-v1`, seed 2026120113. The mounted manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [deposited archive](../../../reciprocal_seam/runs/manifest.json) fixes the enrolled chart. The [earlier round trip](../../../reciprocal_seam/openwave/row_02/closed_field_work/README.md) used local work and a calorimeter. Here the primary instrument compares phases. These are predictions for fresh trials. No archive records these choices or their interference.

Observer 10 holds the negative lower. An upper is at 11, a vacancy at 13 and compensating colours at 36, 39 and 74. Write A for 10–11 and B for 10–13. Initially the electric means on 10–36, 36–39 and 36–74 are −3, −1 and −1 in thirds. All other electric means and all magnetic means vanish. Supply the [displaced c5 preparation](../joint_field/ACTION.md). Use the actual [whole exchange](../../../reciprocal_seam/electric.py) before a field interval, followed by its inverse after the interval. The signed change on the outgoing link is +3. A dot means no transfer. Each observer counts continuing records from preparation. Use one inherited field step per matched interval. All arms share a final count. At a shared boundary complete the return before starting the next trip. The apparatus supplies this sequence of instantaneous writes around the free steps.

The new instrument requires coherent control of those bookings and erasure of the route outside the field and the test arm. No one resolves a stock in flight. Compare two final arms a,b by recording the plus probabilities with relative settings 1 and −i on separate copies. Then Z(a,b) = (2P−1)+i(2Q−1) is the overlap in that order. The same command must have the same phase wherever it is used. The field step and whole exchanges are inherited. The arm control and ability to compare these preparations are supplied, as is the [phase convention for translated sectors](../joint_field/ACTION.md). The registered free tree remains unchanged.

## What the phase measures

Let 0 be idle, a an itinerary returning all matter, and b the same itinerary one count later. Allow an arbitrary reproducible scalar phase on each arm. Compute

    T = Z(a,b) / (conj(Z(0,a)) Z(0,b)).

Scalar phases cancel, including any common price for conserved stocks. They can differ between commands. Pair-specific detector phases need not cancel. A permanent mark distinguishing the routes can make a fringe vanish. In that case this comparison is unavailable. Reversing early and late reverses the phase.

For coherent displacements α and β relative to the same final reference, the normalized oscillator overlap is exp(−‖α‖²/2 − ‖β‖²/2 + α†β) up to those phases. This follows by summing equal occupation numbers in the normalized coherent vectors. Thus T = exp(α†β). Its argument is fixed modulo 2π. The Cauchy bound |α†β| ≤ √(−2 log|Z(0,a)|) √(−2 log|Z(0,b)|) fixes the branch when below π. It is below .30 even by adding the norms of four individual trips on this run.

Use the [source-derived field action](../../research/observer_clock/ACTION.md#2-a-discrete-field-action-and-its-independent-recovery). Let s be a nonzero singular value of the area-normalized incidence C A⁻¹ᐟ², d = h s, and x,z be signed electric and area-weighted magnetic displacement on that plane. The step and canonical commutator are

    M(x,z) = (x + d(z−d x), z−d x),     [x,z] = i κ s.
    Q(x,z) = x²+z²−d x z,               χ = h/(2κ).

The free step preserves Q. In the shear that completes its square, the complex displacement is

    α(x,z) = [√(1−d²/4) x + i(z−d x/2)] / √(2κ s √(1−d²/4)).

Here 0 < d < 2. The early signal has evolved one extra step relative to the late signal. Substituting M(x,z) for the early displacement gives

    Im[conj(α(M(x,z))) α(x,z)] = [(M x) z − (M z) x]/(2κ s) = χ Q(x,z),

where M x and M z denote the two output coordinates. Sum over the noncentral modes. Charge return removes the longitudinal change and the central magnetic sector stays fixed. The [Lean check](Work.lean) proves conservation, the oriented identity, its finite sum, the single excursion identity and the scalar cancellations. The oscillator identification, prepared arms and phase extraction are separate hypotheses and derivations.

**The result is χQ of the signal.** For a stationary zero-radiation reference this gives the entire field excess. A moving background contributes an interference term. The invariant differs from the [continuous logarithm of the free update](../joint_field/RANGE.md). It has no independently established conversion to joules.

## Calibrating on A and predicting B

On a single interval the displacement from a signed write j on one mode after return is (−d² j,−d j). Its quadratic is d² j². Let K = h² C A⁻¹ Cᵀ. The observed change δ on the driving link after a write J and return is −J Kₐₐ against the idle copy. Thus the phase is −χ J δ. Neither a known face area nor an external pulse angle enters this inversion.

| Comparison | Electric change at return | Delay phase in radians | Inferred χ |
|---|---:|---:|---:|
| A calibration | −.402298851 | .011174968 | .009259259 |
| B held check | −.468965517 | .013026820 | .009259259 |
| 0–16 bridge control | 0 | 0 | Undefined |

Use the first four matched counts with the only transfer in the fourth interval, and one more count for the delayed version. The active A reading at count four is −1.373524355. Subtracting the idle reading −.971225504 is essential. In the single-trip bank all fringe magnitudes exceed .96. At absolute probability error ε the triangle angle error is at most 3 asin(2√2 ε/.96). With ε = .0001 and error at most .001 in the subtracted δ, the error on χ is below .00076 by the quotient bound (angle error + 3χη)/(3(|δ|−η)), η = .001. These are instrument tolerances, not acquired shot counts.

## Background work on 81 schedules

Use all 3⁴ choices of A, B or idle over four counts, followed by one idle count. Let Jₜ denote the full signed added field during interval t and yₜ the actual electric mean after returning to baseline charge at its start. Write mₜ for the corresponding mean on the idle copy, including m₋₁ = m₀ for zero initial magnetic mean. The field price change is

    Δ⟨χQ⟩ = arg T + χ Σₜ Jₜ · (mₜ₋₁ − mₜ₊₁).

Indeed the local jump from old to new contributes χ times (new−old)·(yₜ+yₜ₋₁) plus χ times the change in their squared lengths. Use the step relation h C Bₜ = yₜ−yₜ₋₁. The squares telescope including the final return. Summation by parts separates the idle term above from the work of the signal alone. This calculation combines simultaneous changes before taking the centred reading. The covariance remains the same on each sharp itinerary.

For `AB.A.` the three probability pairs for (idle,early), (idle,late), (early,late) are (.954293,.697450), (.961825,.320875) and (.857935,.154941). Their phase is .01291543. Adding the background contribution .04497196 gives .05788738. Simply adding the isolated signal prices gives .03537676 and misses interference. The [effective action](ACTION.md) predicts every signal price and the signed electric responses from the single-trip bank alone. The [raw Collider evolution](meter.py) checks every total, with [independent exact rational work](test_influence.py) on the deposited chart.

## What this leaves open

All matter is restored in both delayed alternatives. The calibration constrains the field part of a possible energy account. No work for the controller or absolute creation price is measured. The [compensated charge identity](../calibration/STORE.md#can-the-field-take-the-charge-by-itself) still holds. This supplies no missing charged reservoir for [OW-15](../row_15/README.md). Use a reference with a known change of energy outside these conserved totals or prove a rest-energy relation for the same identified body.

## Replay

From RER with the sibling Collider checkout and the mounted archive, use the following commands. The receipt includes the hashes of the Collider chart and step implementations. The Python tests use the deposited data. The Lean file verifies finite algebra only.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.influence
for r in meter geometry predict; do
  .venv/bin/python -B -W error -m "$m.$r" --mounted
done
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_influence"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/influence/Work.lean)
~~~
