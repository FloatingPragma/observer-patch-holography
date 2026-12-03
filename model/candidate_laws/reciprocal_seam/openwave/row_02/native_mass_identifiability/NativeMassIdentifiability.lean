import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace ReciprocalSeam.Row02

/-- A uniform scalar phase on one admitted sector does not alter a complete
outcome probability, including outcomes with coherently recombined paths. -/
theorem outcome_phase_invisible {ι : Type*} [Fintype ι]
    (amplitude : ι → ℂ) (z : ℂ) (hz : Complex.normSq z = 1) :
    Complex.normSq (∑ i, z * amplitude i) = Complex.normSq (∑ i, amplitude i) := by
  rw [← Finset.mul_sum, Complex.normSq_mul, hz, one_mul]

/-- Disjoint reference sectors are sampled incoherently. Each sector may
receive its own scalar phase. -/
theorem recorded_mixture_phase_invisible {σ ι : Type*} [Fintype σ] [Fintype ι]
    (weight : σ → ℝ) (amplitude : σ → ι → ℂ) (z : σ → ℂ)
    (hz : ∀ s, Complex.normSq (z s) = 1) :
    (∑ s, weight s * Complex.normSq (∑ i, z s * amplitude s i)) =
      ∑ s, weight s * Complex.normSq (∑ i, amplitude s i) := by
  simp only [outcome_phase_invisible _ _ (hz _)]

/-- Classical feedback chooses a sequence by the recorded history. Along any
such history the individual sector phases multiply to another unit phase. -/
theorem history_phase_invisible {ι : Type*} [Fintype ι] (amplitude : ι → ℂ)
    (phases : List ℂ) (hphases : ∀ z ∈ phases, Complex.normSq z = 1) :
    Complex.normSq (∑ i, phases.prod * amplitude i) = Complex.normSq (∑ i, amplitude i) := by
  apply outcome_phase_invisible
  induction phases with
  | nil => simp
  | cons z tail ih =>
    rw [List.prod_cons, Complex.normSq_mul, hphases z (by simp), one_mul]
    exact ih (fun y hy => hphases y (by simp [hy]))

/-- Offsets proportional to the conserved count cancel even with nonzero work. -/
theorem work_difference_invariant (initial final kInitial kFinal offset : ℝ)
    (hk : kInitial = kFinal) :
    (initial + offset * kInitial) - (final + offset * kFinal) = initial - final := by
  rw [hk]
  ring

/-- Exact, independently measured additivity would satisfy the two-copy check.
But an inherited ambiguity per copy survives the ratio and hence that check
cannot be used to establish the one-copy energy dictionary itself. -/
theorem two_copy_anchor_preserves_additivity (single pair offset anchor : ℝ)
    (h : pair = 2 * single) (hnz : single + offset ≠ 0) :
    anchor * ((pair + 2 * offset) / (single + offset)) = 2 * anchor := by
  rw [h, show 2 * single + 2 * offset = 2 * (single + offset) by ring,
    mul_div_cancel_right₀ _ hnz]
  ring

end ReciprocalSeam.Row02
