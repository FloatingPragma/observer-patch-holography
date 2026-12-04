import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

/-!
# Finite comparisons of a tagged line

The two components represent paired quadrature readings at one observer's
successive appointments. A recurrence marker is a phase per observed interval,
not a proper frequency. The source and receiver must identify the same line
and independently compare their elapsed readings before inferring a frequency
ratio. Neither an emission tag nor a field-step label proves those premises.
-/

namespace ReciprocalSeam.Layer2PhaseLine

abbrev Reading := ℝ × ℝ

/-- Real second-order law for two quadratures of one component. A common
coefficient in this law is a hypothesis about these observer records. -/
def StepLaw (c : ℝ) (before middle after : Reading) : Prop :=
  before.1 + after.1 = 2 * c * middle.1 ∧
  before.2 + after.2 = 2 * c * middle.2

/-- A projection of the two three-sample comparisons onto the middle readout.
It avoids dividing by either quadrature separately. -/
noncomputable def recurrenceMarker (before middle after : Reading) : ℝ :=
  ((before.1 + after.1) * middle.1 + (before.2 + after.2) * middle.2) /
    (2 * (middle.1 ^ 2 + middle.2 ^ 2))

theorem recurrenceMarker_eq {c : ℝ} {before middle after : Reading}
    (visible : 0 < middle.1 ^ 2 + middle.2 ^ 2)
    (reads : StepLaw c before middle after) :
    recurrenceMarker before middle after = c := by
  unfold recurrenceMarker
  apply (div_eq_iff (mul_ne_zero (by norm_num) visible.ne')).2
  rw [reads.1, reads.2]
  ring

/-- The first three readings fix the next recording if the same component
obeys the same recurrence through the held-out appointment. -/
theorem heldReading_eq {c : ℝ} {r₀ r₁ r₂ r₃ : Reading}
    (visible : 0 < r₁.1 ^ 2 + r₁.2 ^ 2)
    (calibration : StepLaw c r₀ r₁ r₂)
    (held : StepLaw c r₁ r₂ r₃) :
    r₃ = (2 * recurrenceMarker r₀ r₁ r₂ * r₂.1 - r₁.1,
      2 * recurrenceMarker r₀ r₁ r₂ * r₂.2 - r₁.2) := by
  rw [recurrenceMarker_eq visible calibration]
  apply Prod.ext
  · change r₃.1 = 2 * c * r₂.1 - r₁.1
    linarith only [held.1]
  · change r₃.2 = 2 * c * r₂.2 - r₁.2
    linarith only [held.2]

/-- An ideal phase reading can retain both quadratures, yet still tie each
phase increment to the product of a rate and a local duration. -/
noncomputable def phaseWord (rate elapsed : ℝ) : Reading :=
  (Real.cos (rate * elapsed), Real.sin (rate * elapsed))

theorem phaseWord_cadence_degeneracy (rate elapsed : ℝ) {g : ℝ} (hg : 0 < g) :
    phaseWord (rate / g) (g * elapsed) = phaseWord rate elapsed := by
  have h : rate / g * (g * elapsed) = rate * elapsed := by
    field_simp [hg.ne']
  simp only [phaseWord, h]

/-- Even an entire record train at integer multiples of one cadence is shared
by frequencies one and one half if the compared intervals have not been
independently calibrated. The source line can be held fixed at frequency one. -/
theorem no_rate_reader_from_uncalibrated_words :
    ¬ ∃ readRate : (ℕ → Reading) → ℝ,
      (readRate (fun n => phaseWord 1 (n : ℝ)) = 1) ∧
      (readRate (fun n => phaseWord (1 / 2) (2 * (n : ℝ))) = 1 / 2) := by
  rintro ⟨readRate, first, second⟩
  have h : (fun (n : ℕ) => phaseWord (1 / 2) (2 * (n : ℝ))) =
      (fun (n : ℕ) => phaseWord 1 (n : ℝ)) := by
    funext n
    exact phaseWord_cadence_degeneracy 1 n (by norm_num)
  rw [h, first] at second
  norm_num at second

/-- Compare the rates of the same line by identifying equal, unwrapped phase
spans at the two observers and comparing elapsed durations in the same
units. Equal wrapped sine and cosine alone do not identify phase spans. -/
theorem frequency_ratio_of_matched_phase {emitted received emitElapsed receiveElapsed : ℝ}
    (source : 0 < emitted) (receiveClock : 0 < receiveElapsed)
    (matched : emitted * emitElapsed = received * receiveElapsed) :
    received / emitted = emitElapsed / receiveElapsed := by
  apply (div_eq_div_iff source.ne' receiveClock.ne').2
  exact matched.symm.trans (mul_comm _ _)

/-- Exact paired phase readings remain compatible with an extra wrapped
turn unless unwrapping is established. -/
theorem wrapped_readings_periodic (advance : ℝ) :
    phaseWord (advance + 2 * Real.pi) 1 = phaseWord advance 1 := by
  simp [phaseWord, Real.cos_add_two_pi, Real.sin_add_two_pi]

end ReciprocalSeam.Layer2PhaseLine
