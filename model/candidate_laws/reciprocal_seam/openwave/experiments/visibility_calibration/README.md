# Two waits predict the voltage and a later charge reading

**A change in the strength of interference tells us how a charge will affect a different charge later.** On the complete 80-owner sphere we kept only the sizes of interference fringes after one and two comparisons. No signed pulse, phase, mode profile, field step or action scale entered the inference. It recovered a phase scale of **0.083333333334 radians per elementary transfer** and predicted all six sign reversals of the released pairs to nine decimal places. A common amount of extra noise can imitate a different scale. One independent phase comparison resolves that particular ambiguity.

These are calculated probabilities for calibrated instruments on the model. The forecasts use data separate from the target records. The authors knew the published results. No new blind observer trial or physical measurement is claimed.

[Plan](DESIGN.md) · [Follow-up](FOLLOWUP.md) · [Acquisition](measure.py) · [Decoder](infer.py) · [Fringes](visibility.json) · [Prediction](assessment.json) · [Reduced experiment](followup.json) · [Finite identities](Scale.lean) · [Independent audit](AUDIT.md)

## What the observers compare

In release `20261203-electric-seams-v1`, seed 2026120113, observer 0's Level 1 component has 105 mutually enrolled seams. The [catalogue](../../../runs/manifest.json) SHA-256 is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The [three pairs](../../row_23/released_onset/README.md) are 1–3, 10–11 and 25–66. Their run manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

* At one contact, compare keeping the lower stock parked with a [full exchange](../../../electric.py) with a vacancy. The write is three electric thirds, in the orientation with the lower stock first. The reverse orientation reverses the sign. At two disjoint contacts use two such writes against parking. At adjacent contacts start at the common owner and compare the two possible destinations. Each arm uses one appointment. Remote colour thirds balance the lower stocks and a static gradient supplies their initial divergence.
* Start the wait just after the write. Let the field evolve freely. At the terminal instrument bring the stocks and current labels back along the same paths before any further free step. Matched copies with different controller phases give the maximum minus minimum probability of one output. Store just this positive visibility. A common background displacement and any branch phases disappear from this statistic. The controller must erase its path record. The coherent choice of swaps and the final interferometer are supplied apparatus.
* The owners compare one and two counts on their own continuing clocks under c3 and c6. Only the first-wait singles and pair comparisons, plus the sum of the second-wait single losses, set the forecast. No chart coordinates are passed to the decoder. It uses which local reading is positive on each contact. The labels of the three actual births specify which predictions to compare.

## What came out

| Held comparison | Largest absolute difference |
|---|---:|
| Second-wait matrix, apart from its supplied trace | 1.87 × 10⁻¹² |
| All 11,025 static voltage transfers against an independent grounded solve | 2.20 × 10⁻¹¹ |
| Nine signed electrical responses per unit transfer over 1,025 waits | 7.39 × 10⁻¹⁰ |
| 12 conditional complex interference readings over those waits | 3.35 × 10⁻⁹ |

The [later receiver](../../row_23/released_onset/PROOF.md) compares its two paths while the third pair goes unread. The six predicted and observed rates where the signed response crosses zero, in inverse local records, are 10→1 .079409631, 25→1 .084478644, 1→10 .063690783, 25→10 .065376567, 1→25 .062808592 and 10→25 .062244729. These are rates for weighting waits, without any identification as energy or physical range. The held data are [12,300 terminal comparisons](../../row_23/released_onset/records.json). The voltage check compares two model calculations. It does not count 11,025 independent experiments.

## Why the inference works

For transfer vector u let Dₙ(u) be minus the log of the measured visibility. In the [c4 oscillator and c5 ground](../../row_04/quantum_flight/PROOF.md) a write displaces a mode by α. After n free comparisons and undoing the write, the remaining displacement is (exp(−inφ)−1)α. Its vacuum overlap has magnitude exp[−|α|²(1−cos nφ)]. The [area-weighted bound](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) keeps 0 < φ ≤ π/3 on each radiative mode of this chart. Write Pⱼ for its orthogonal projector in the **electric seam** basis. Equal calibrated transfer magnitudes q give

    Dₙ(u) = uᵀ Xₙ u
    Xₙ = Σ θ (1−cos nφⱼ) Pⱼ / sin φⱼ
    θ = h q²/(2κ) .

The factor follows from the symmetric momentum of the staggered step. With squared frequency k and ν² = k(1−h²k/4), the coherent displacement has squared length q² uᵀPⱼu/(2κν), and sin φ = hν. The [direct acquisition](measure.py) advances real positions and fluxes and evaluates the vacuum distance. It uses the registered constants. The estimator receives none of those constants.

Polarize the measured quadratic using the difference or sum of writes. On each positive eigenvalue x of X₁, the second loss y satisfies

    x = θ tan(φ/2),    y = 4x θ²/(θ²+x²).

For fixed positive x the last expression increases strictly from zero to 4x. Hence a single trace fixes one positive θ. Even one second-wait diagonal with some radiation suffices, since the weights on its positive lines are known from X₁. On 0–3 alone the inferred value is 0.08333333334. Conversely the first wait alone leaves the algebraic family φ = 2 atan(x/θ) if no spatial law is supplied. Degenerate eigenvectors can rotate within each equal-eigenvalue space without changing any prediction. [Scalar proofs](Scale.lean)

The inferred null projector P₀ on this closed chart is the static gradient response. The 26 positive directions fill the cycle space since the connected component has 105 edges and 80 owners. Each circulation is divergence-free. The independent check grounds owner 0, forms the reduced incidence D and solves for Dᵀ(DDᵀ)⁻¹D. For a held unit impulse and the relative action of two charge alternatives, respectively, we predict

    Eₙ = P₀ + Σ cos((n+1/2)φⱼ)/cos(φⱼ/2) Pⱼ
    Fₙ = θ [n P₀ + Σ sin(nφⱼ)/sin φⱼ Pⱼ] .

The first recurrence follows from starting at fixed magnetic flux. Summing it through n−1 gives the second after multiplication by θ. For receiver i and unchanged or moved bits b at the other two contacts, the complex output is exp[−(Xₙ)ᵢᵢ − i((Fₙ)ᵢᵢ+2(Fₙb)ᵢ)]. This uses the zero extra linear term of the electric lift. A sector-specific phase could change the latter reading while preserving the visibility.

## Precision, clock and noise

The stored visibility rounding is at most 0.5 × 10⁻¹². All values exceed .75. The logarithm and polarization then give entry errors below 1.1 × 10⁻¹² and a spectral error at most 105 times this. The true rank on the stated chart is 26. The least retained eigenvalue exceeds .01542. For the scale bracket move every measured eigenvalue through its error interval and vary the trace by its single-reading error sum. On the true branch x ≤ θ/√3 and θ is at least √3 times the least possible largest eigenvalue. Throughout the candidate range x < θ, so y increases with x too. The resulting interval, rounded outward to the displayed digits, is [.08333332985, .08333333390]. This propagates input rounding in real arithmetic. Numerical residuals for the matrix replay are separate. The input precision is a simulation assumption. No comparable laboratory shot budget is assumed.

* **A different clock.** Keep only records two and four. The inferred scale becomes .10794738. On this clock the second matrix fails by .00650. Each direction would need its own rescaling by 2 cos φ. A single line alone cannot generally reveal this ambiguity.
* **A different source of noise.** Increasing every vacuum covariance by 25% multiplies all losses by 1.25. The two-wait test passes with apparent scale .10416667. The phases do not change, and the complex prediction fails by as much as 1.977. A single conditional phase, at receiver 1 after two comparisons with the 10 branch toggled and 25 unchanged, gives .003831417625 radians. At this delay the branch difference is 4θ times the corresponding off-diagonal of the inferred cosine operator. The constant single-site phase cancels. Its sign is fixed by the oriented transfer. The branch has no wrapping ambiguity for a common noise multiplier ≥1 and 4θ inferred below π. This [check](followup.py) recovers multiplier 1.249999999 and the predicted complex outputs within 1.74 × 10⁻⁷ on the reduced survey. Other noise spectra or charge-dependent cross terms require fresh controls.
* **Fewer comparisons.** Starting with single losses, choose the largest unexplained diagonal, measure its missing pair entries and subtract its rank-one contribution. In exact arithmetic a zero residual diagonal forces the whole positive residual to vanish. On the rounded bank the stop at 10⁻⁹ uses 26 pivots, 2,484 first-wait settings. All 3,081 omitted pairs agree within 1.69 × 10⁻¹¹ in matrix entries. With the largest first diagonal, 37–78, as the only second-wait read, the 2,485 settings give .08333333332. All six crossings agree to nine decimal places. The normalized pulse and overlap residuals are below 1.13 × 10⁻⁷ and 2.45 × 10⁻⁸. The reduced replay using all 105 second-wait singles for the trace and a separate check with 0–3 alone each shift the last digit of two crossings. The full survey and reduced schemes have different numerical precision. A setting means a fringe, with multiple preparations for its readout.

Only after supplying the measured incidence and the declared area normalization can we compare 2(I−cos φ) to h² C A⁻¹ Cᵀ. Their traces give h ≈ 1/3. The residual across all entries is below 4.76 × 10⁻¹⁰. Supplying q = 3 then gives κ ≈ 18. This identifies two calibrations from measurements in the simulated construction. It does not explain why nature would choose those numbers.

## Reuse and limits

OW-04 and 29 can use the same optical calibration. OW-20 gets voltage differences independently of a spatial ruler. OW-23 gets a prediction of its varying response from a constant strength, and OW-31 gets a test of the common quantum phase convention. The inference requires the positive-frequency oscillator branch, the stated c5 hypothesis or an independent phase check, the same transfer standard and clock across settings, and completion of the radiative span for the static comparison. It establishes neither inverse-distance geometry, an absolute time unit, physical polarization nor a running effective charge. No grade changes.

From RER with NumPy, SciPy and pytest installed, run

```sh
m=model.candidate_laws.reciprocal_seam.openwave.experiments.visibility_calibration
python3 -B -m "$m.measure"
python3 -B -m "$m.followup"
python3 -B -m pytest --import-mode=importlib -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/experiments/visibility_calibration
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/experiments/visibility_calibration/Scale.lean
```
