import Mathlib

namespace NativePhaseReference

/-- A native comparison of the two enrolled material clock hands reads the
squared overlap. The result is even in the oriented local clock difference. -/
noncomputable def clockMinus (phase : ℝ) : ℝ :=
  (1 - Real.cos phase) / 4

theorem swap_word_cannot_select_clock_orientation (phase : ℝ) :
    clockMinus (-phase) = clockMinus phase := by
  simp [clockMinus]

/-- An outbound and an immediate reciprocal booking see the same native
overlap after the common product turn. The two count laws cannot distinguish
the phase orientations when the independently calibrated local times agree. -/
theorem two_book_law {Word : Type*} (wordProbability : ℝ → Word → ℝ)
    (phase : ℝ) (outward returnWord : Word) :
    wordProbability (clockMinus (-phase)) outward *
      wordProbability (clockMinus (-phase)) returnWord =
    wordProbability (clockMinus phase) outward *
      wordProbability (clockMinus phase) returnWord := by
  rw [swap_word_cannot_select_clock_orientation]

/-- A supplied clock advance can rotate the tagged odd precommit response.
The X pointer distinguishes opposite advances while the Y pointer and the
original sharp probabilities agree. -/
theorem opposite_clock_attachments (strength phase : ℝ) :
    strength * Real.sin (-phase) = -(strength * Real.sin phase) ∧
    strength * Real.cos (-phase) = strength * Real.cos phase := by
  constructor
  · rw [Real.sin_neg, mul_neg]
  · rw [Real.cos_neg]

end NativePhaseReference
