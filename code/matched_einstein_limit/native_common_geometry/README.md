# One source for native clocks and material images

Observers can predict two material images from the **complete clock record** on the same 80-cell source. Keeping twelve mean ranges loses source information: two positive stocks agree on every mean but differ by about **0.000100** in a return-time probability and **0.000142** in a transmitted pixel. Retaining 31 existing timestamp bins resolves that ambiguity and predicts all 25 pixels for both probe charges. The image and clock laws come from separate native propagation calculations. Identifying these records with proper curvature, conserved regional stress and a physical Newton coupling requires additional evidence.

[Computed laws and complete synthetic counts](results.json) · [Finite calibration and identifiability proofs](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/Lean/ObserverPatchHolography/EinsteinBranch/NativeCommonGeometry.lean) · [Code and replay](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/code/matched_einstein_limit/native_common_geometry/measure.py)

## Source and instruments

The preparation is the faithful two-head source of the [full-algebra survey](../source_implication/full_algebra/PROOF.md), on the 80-cell Interval Echo board with native contrast eight. Its enrolled algebra is M₄ ⊕ M₄, with left-head reversal even or odd and right reversal even. The source readout is specified by actual port launches, sharp first arrivals, round-trip bins and missed returns. No observer receives the simulator density or source label. The density matrix computes and audits the outcome law.

The four ranging stations have ports (0,1,38,39). Twelve directed routes use independent material-clock appointments at half exchange units, capped at twelve appointments. A fair vacancy/excess lottery hides the probe charge in the timing record. The 31 retained pre-cap bins and their affine calibration come from the [integer native-clock certificate](../source_implication/full_algebra/reuse/CLOCK_HISTORY.md). This is the complete register; timeouts stay in each launch denominator.

The second instrument launches a vacancy or excess from each of five pixels beside gateway (1,38), waits four exchange-clock units and resolves five opposite pixels or the outside outcome. Its raw pixel probabilities are Tr(Eᵢρ), where Eᵢ = Kᵢ†Kᵢ is derived from the native flight block. This instrument uses no postselected head comparison or source-dependent target gate. The spatial bearings and clock commands are supplied apparatus. The two material labels have no photon identification in this calculation.

## A calibrated implication on every source

Write the 31 real source coordinates as x, the timestamp probabilities as y = b + Ax, and one pixel probability as p = c + gᵀx. The clock matrix A is calibrated independently of g and the held source. Its certified inverse exists on the entire normalized enrolled algebra. Therefore

    p = c + wᵀ(y − b),   w = A⁻ᵀg.

This is an exact finite implication when the source/readout operators are exact. `forecast_of_clock_inverse` proves it in Lean. `no_forecast_on_hidden_direction` proves that any extra observable which changes in ker(A) cannot be recovered from those incomplete records. The numerical pixel forecast uses rounded dyadic weights with denominator 2⁴⁰ and intercept denominator 2⁵⁰. Its affine residual is checked with exact rational arithmetic; it is not fitted to held images.

The preparation pairs used for the mean-range witness are selected by the native mean-range and pixel operators, without using entropy, an Einstein residual or an astronomical target. A rational right-inverse certificate for the twelve true native mean effects gives an exactly mean-invisible direction near the encoded one. The receipt carries its correction bound. The two preparations are positive with minimum eigenvalue above 0.09, so the correction remains inside the physical preparation domain. Their time bins and material pixels separate them. Complete timestamps break this source ambiguity; averaging to twelve ranges discards it.

The seven held stocks are the selected reference, tracial source, the two mean-range witnesses, parity-swapped reference and the volume-compensated small ordinary and collar interventions. The observer's forecast receives timestamps and fixed calibration only. The source matrix and its preparation name occur in the forward audit, outside that decoder.

## Error and count provenance

The [pixel calibration](pixel_effects.json) stores exact integer four-tick camera effects and the twelve mean-range effects. Regeneration uses the existing fixed-point Chebyshev recurrence and its error proof: each four-by-four wave block has operator error below 10⁻¹⁹, hence Eᵢ has error below 3×10⁻¹⁹. The mean-effect operator error is the exact rational value returned by `native_precision.exact_effects`. Clock-matrix and offset errors are the independently certified values in `full_clock.json`.

For normalized source coordinates, every |xⱼ| ≤ 1. Let r denote the exactly evaluated affine score residual. If a and b are the clock matrix-entry and offset allowances, the pixel prediction error is at most

    r + ‖w‖₁(31a + b) + 31(6×10⁻¹⁹) + 3×10⁻¹⁹.

The code adds 2×10⁻¹² for binary64 source conversion and contractions: scores have total absolute weight below 200 and at most 31 terms. This assumes IEEE 754 round-to-nearest with no overflow. The separate floating forward timing matrix is compared coefficientwise with the integer calibration. Its measured matrix/offset discrepancy contributes an additional bound before comparing the forward simulated records. The camera effects are also compared with a separate floating exponential, without using that exponential as the proof of their enclosure.

Every held stock has 2⁶⁰ **synthetic** starts per directed route and per image emitter. A route bank retains its selected counts and all other/time-out counts. Every image retains five hit counts and the outside count. The same timestamp acquisition predicts both charges. Hoeffding bounds and one union bound cover the complete set of recorded frequencies at 99% under the computed outcome laws. `score_error_bound` propagates each count uncertainty through the actual frozen weights. Draws test the sampler; the native laws, calibration certificate and finite implication carry the physical model claim. These are model experiments, not laboratory measurements.

## Testing scalar calibration transfer

On the same reference, the ordinary unread-sign direction and independent-partner collar direction are compensated by the measured right-head rotation to keep radar volume fixed to first order. The radar-area held/ordinary ratio is 0.56442614. At camera appointment one the image-area ratios are 0.29740181 for a vacancy and 0.29653173 for an excess. At appointment four they are 0.31123557 and −0.26877894. All appointments one, two, four and eight are retained. Ordinary energy alone cannot calibrate these images as the same regional scalar area response. The full timestamp forecast nevertheless predicts their material probabilities.

These ratios concern specific material images. They do not refute every common metric, since image shape can also depend on material interactions and on geometric components absent from the scalar area comparison. Their separation cannot be removed by declaring the residuals to be unobservable: the time bins and image pixels resolve them.

Changing native contrast from eight to four keeps the host, load alphabet, source preparations and decoder fixed. Its pixel forecast fails, showing that the fixed native dynamics contribute to the relation. This is a calibration transfer across source preparations, with a deliberately different law as a control. The zero source contrast gives zero record contrast; it does not test gravity.

The measured finite ordinary gain is η = 23.1042361965 nats per squared survey-range unit. Its inverse 1/(4η) = 0.01082052650 is a conditional conversion coefficient. Calling it Newton's constant requires the independent proper-ball and source-stress identifications of the Einstein theorem. The four-station tetrahedral area, a complete source readout and a prediction of material images do not supply those identifications.

## Reproduce

From the RER root, the bounded replay preserves the archived receipt:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=code:. .venv/bin/python -m matched_einstein_limit.native_common_geometry.measure
```

The explicit `--write` option creates or replaces the research receipt. The full integer calibration regeneration is separate:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=code:. .venv/bin/python -m matched_einstein_limit.native_common_geometry.kernel_calibration
```

Build the formal statements from `Lean/` with `lake build +ObserverPatchHolography.EinsteinBranch.NativeCommonGeometry`. All five declarations have no admissions. Source hashes bind the local files beyond RER commit `d1108910a827557d95858d0decd79e579af49b34`. The source, clock program, image apparatus and scientific target were known in this exploratory research. No prospective OpenWave validation is claimed.
