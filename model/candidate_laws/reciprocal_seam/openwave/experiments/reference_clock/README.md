# Does a prepared link value slow the pair clock, or does it change its generator?

This experiment serves link 9 of the [row 27 solution](../../solutions/row_27.md#the-chain), the clock part of gate G1 of the [spacetime paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L232): a hand that reads proper time on the events of the signal. A source that slows a clock rescales the time of its evolution. A source that shifts one level of the clock changes its generator. Both change a fitted frequency, and a clock comparison reads a lapse only in the first case. The theorem on test is `prop:reference-clock-witness` ([L530](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L530); Lean [`ReferenceClock.witness_conserved`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ReferenceClockInvariant.lean#L72), [`witness_reparameterization`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ReferenceClockInvariant.lean#L87), [`changed_generator_witness`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ReferenceClockInvariant.lean#L96)): for a reference clock with generator `H_r = E + λ_r P`, the witness `W = p_E + λ_r p_P` of two queries on matched cohorts is constant under the clock's own evolution at every rate and every reparameterization of its time, and it changes by `-d [p_P(t) - p_P(0)]` when the evolution conserves `H_r + dP`. The experiment applies the witness to the pair clock of the [declared construction](../README.md#five-instruments-on-the-complete-small-spheres), whose frequency depends on the link value of its seam. It ran in the [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/2797d7aa87c66a8d0daf24219ffc6118add5ea14/science/reference_clock).

## The test

**Preparation.** The complete Level 2 sphere (320 observers) of seed 2026120113 in release `20261203-electric-seams-v1`, electric pin `161baf823dbdb809627b254cf5c2020964460dc2`. Strict birth 0 joins owners 1 and 66 at service rank 12. Its pair code has two words: in `w0` the link of the seam keeps its value `F`, in `w1` the two weak stocks are exchanged and one charge unit has crossed the seam. The commissioned circuit `controlledResponse` of the Collider's unified instrument compiles `exp(-i t H_F)` in 512 steps with `H_F = E + g δ(F) P`, where `E` projects on the singlet that the strict write leaves, `P` on the word `w0`, and `g δ(F)` is the difference of the declared link energies of the two words. Every cohort starts from `w0`. The coupling is `g = 1` and the booked exposure `t = π/2`.

**The reference clock** is the circuit at `F = 0`, with `λ_r = -1/2`. A prepared link value `F` gives `H_F = H_r + dP` with `d = -gF/3` for owner 1 and `+gF/3` for owner 66.

**Observers.** Owners 1 and 66 each read the pair from their own end. The flux query asks whether the link kept its prepared value (`p_P`). The phase query asks whether the pair is the singlet (`p_E`). A second quadrature is a third reading for the controls. The weights are exact outcome weights of specified preparations, and no shot is drawn.

**Comparison.** Named by the proposition: the change of `W` between the untouched preparation and the booked exposure, against an allowance `(1 + |λ_r|)(2b + 2 × 10⁻¹⁰)`, where `b` bounds the distance of the compiled circuit from `exp(-i t H_F)`. For a changed generator the proposition predicts `ΔW = d sin²(ωt/2)/ω²` with `ω² = 1 + (g δ(F))²`.

**Controls that can fail.** (1) Supplied rate: the reference generator at one half, two and three times the exposure has to keep `W`, and its three readings have to move, since a control at which the readings repeat tests nothing. (2) Uncoupled nulls: at `g = 0` the link values −3 and +3 have to keep `W`. (3) Equal gaps: two settings with opposite detuning have the same gap, so their flux returns and a frequency fitted to them agree, and the witness has to separate them. (4) The other end: owner 66 at the negated link value has to record the weights of owner 1. (5) Mutations of the stored record have to be refused, and a reconstruction that shares no code with the runtime has to return every number.

## Result

Owner 1 at the booked exposure π/2 ([notes](https://github.com/muellerberndt/large-defect-collider/blob/2797d7aa87c66a8d0daf24219ffc6118add5ea14/science/reference_clock/NOTES.md), [results](https://github.com/muellerberndt/large-defect-collider/blob/2797d7aa87c66a8d0daf24219ffc6118add5ea14/science/reference_clock/results.json)):

| Link value `F` in thirds | `g δ(F)` | `d` | Change of `W` | Allowance | Verdict |
| ---: | ---: | ---: | ---: | ---: | --- |
| −3 | 1/2 | 1 | +0.4737387430 | 0.0000062521 | changed |
| 0, the reference clock | −1/2 | 0 | −0.0000001393 | 0.0000062521 | constant |
| +3 | −3/2 | −1 | −0.3003684656 | 0.0000289881 | changed |

The two changes are the values `d sin²(ωt/2)/ω²` of the proposition. Of the 20 panels of both owners, 12 keep `W` and 8 change it, as the declared settings predict.

| Control | Reading |
| --- | --- |
| Supplied rate, exposures π/4, π and 3π/2 | `W` changes by −1.1 × 10⁻⁸, −9.1 × 10⁻⁷ and −5.0 × 10⁻⁷, inside each allowance. The three readings move by 0.095 to 0.819 in all 18 comparisons of the two owners |
| Uncoupled nulls, `g = 0` at `F = ±3` | `W` changes by −3.1 × 10⁻¹⁴ against an allowance of 1.2 × 10⁻⁶ |
| Equal gaps, the reference and the source at `F = −3` (`ω² = 5/4`) | Flux returns differ by 1.1 × 10⁻¹⁴ and second quadratures by 1.4 × 10⁻¹⁴. The phase queries differ by 0.4737388823, and the witness separates the two settings by the same amount |
| The other end | Owner 66 at the negated link value records the weights of owner 1 with largest difference 0 in ten pairs of panels |
| Reconstruction without the runtime | Every number is returned, and the stored weights differ from the declared circuit at 50 digits by at most 7.1 × 10⁻¹⁴ |

## Scope

**Outcome: one mechanism stopped.** On this construction a change of the pair clock's frequency with the link value of its seam is a changed generator and no change of the clock's rate. A fitted beat frequency does not show this: the reference and the source at `F = −3` return the same flux record. The result identifies no gravitational time dilation and discharges no gate of the chain. It supplies the control that a clock comparison of [experiment D](../../solutions/row_27.md#the-experiment) has to pass before a frequency change counts as a lapse.

The circuit, its dials, the booked exposure, the coupling `g` and the link value `F` are declared controls of the instrument. `F` is a prepared setting of this study. On a parked link (no face step between the exchanges and the last clock pulse) a commissioned return of the two stocks of the booked gateway of owners 64 and 67 around the face of the seam writes whole link values, and both owners recover them ([source-written clock](../../row_27/source_written_clock/README.md)). The booked exposure is a setting of the controller and no proper time of an observer. A constant witness is necessary for a rate change and does not establish one: at one exposure the change vanishes for every `d` when `t` is a multiple of `2π/ω`. The study reads one code of two words on one seam and compares no elapsed time between two observers.

Rows served: 27 (link 9 and the control of experiment D), 26 (gate G1) and 19 (the shared gates).

## Reproduce

The [two-query reconstruction](../../row_27/clock_reconstruction/README.md) infers the signed coefficient of this generator without its exposure or link setting. It tests that coefficient on twelve withheld singlet readings at the same two owners.

In a checkout of the Large Defect Collider at the commit above:

```sh
node science/reference_clock/clock_invariant.mjs --verify
python3 science/reference_clock/reconstruct.py
```

In RER:

```sh
(cd Lean && lake build ObserverPatchHolography.EinsteinBranch.ReferenceClockInvariant)
```
