import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
The two routes in transfer.md carry the same output labels. This file
starts after their amplitudes have been determined. A signed binary mark
uses orthogonal pointers and both answers count. Any unobserved final label
or reference index can be included in the finite sum below.
-/

namespace ReciprocalSeam.TwoRoutes

open Complex

/-- The first and second routes have signed circulation +6 and −6. -/
noncomputable def phase (θ : ℝ) : ℂ := exp (((6 * θ : ℝ) : ℂ) * I)

/-- No pointer, or one pointer common to both routes. -/
noncomputable def arrival (a b : ℂ) (θ : ℝ) : ℝ :=
  normSq (a * phase θ + b * phase (-θ))

/-- Keep both orthogonal pointer answers. -/
noncomputable def marked (a b : ℂ) (θ : ℝ) : ℝ :=
  normSq (a * phase θ) + normSq (b * phase (-θ))

theorem phase_unit (θ : ℝ) : normSq (phase θ) = 1 := by
  unfold phase
  rw [exp_mul_I, ← ofReal_cos, ← ofReal_sin, normSq_add_mul_I, add_comm,
    Real.sin_sq_add_cos_sq]

theorem signed_record (a b : ℂ) (θ : ℝ) :
    marked a b θ = normSq a + normSq b := by
  simp only [marked, normSq_mul, phase_unit, mul_one]

/-- Visibility deficit is an exact test of mismatch, even for unequal arms. -/
theorem deficit (a b : ℂ) (θ : ℝ) :
    2 * marked a b θ - arrival a b θ = normSq (a * phase θ - b * phase (-θ)) := by
  unfold marked arrival
  rw [normSq_add, normSq_sub]
  ring

theorem visibility (a b : ℂ) (θ : ℝ) :
    arrival a b θ ≤ 2 * marked a b θ := by
  rw [← sub_nonneg, deficit]
  exact normSq_nonneg _

theorem maximal_iff (a b : ℂ) (θ : ℝ) :
    arrival a b θ = 2 * marked a b θ ↔ a * phase θ = b * phase (-θ) := by
  rw [eq_comm, ← sub_eq_zero, deficit, normSq_eq_zero, sub_eq_zero]

theorem fringe (a : ℂ) (θ : ℝ) :
    arrival a a θ = 4 * normSq a * Real.cos (6 * θ) ^ 2 := by
  have h : phase θ + phase (-θ) = ((2 * Real.cos (6 * θ) : ℝ) : ℂ) := by
    unfold phase
    rw [mul_neg, ofReal_neg, exp_mul_I, exp_mul_I, cos_neg, sin_neg,
      ofReal_mul 2 (Real.cos (6 * θ)), ofReal_ofNat, ofReal_cos]
    ring
  unfold arrival
  rw [← mul_add, h, normSq_mul, normSq_ofReal]
  ring

/-- Unmarked, signed and phase-reversed arrival rates, with no conditioning. -/
theorem transfer {ι : Type*} [Fintype ι] (a : ι → ℂ) :
    (∑ i, arrival (a i) (a i) 0) = 2 * (∑ i, marked (a i) (a i) 0) ∧
    (∑ i, arrival (a i) (a i) (Real.pi / 12)) = 0 := by
  constructor
  · rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    rw [fringe, signed_record, mul_zero, Real.cos_zero]
    ring
  · apply Finset.sum_eq_zero
    intro i _
    rw [fringe, show 6 * (Real.pi / 12) = Real.pi / 2 by ring, Real.cos_pi_div_two]
    ring

/-- Ordinary two-sided derivative, stated directly in difference quotients. -/
def SlopeAt (f : ℝ → ℝ) (d x : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧ ∀ t : ℝ, 0 < |t| → |t| < δ →
    |(f (x+t) - f x) / t - d| < ε

/-- In an orthogonal mixture with probabilities half plus and minus t,
the symmetric entropy sum is stationary even when the price is not. -/
theorem mixture {f : ℝ → ℝ} {d : ℝ} (hf : SlopeAt f d (1/2))
    {a b : ℝ} (hab : a ≠ b) :
    SlopeAt (fun t : ℝ => f (1/2 + t) + f (1/2 - t)) 0 0 ∧
    SlopeAt (fun t : ℝ => (1/2 + t) * a + (1/2 - t) * b) (a-b) 0 ∧
    a-b ≠ 0 := by
  refine ⟨?_, ?_, sub_ne_zero.mpr hab⟩
  · intro ε he
    obtain ⟨δ, hd, bound⟩ := hf (ε/2) (half_pos he)
    refine ⟨δ, hd, ?_⟩
    intro t ht lt
    simp only [zero_add, add_zero, sub_zero]
    have pos := abs_lt.mp (bound t ht lt)
    have neg := abs_lt.mp (bound (-t) (by rwa [abs_neg]) (by rwa [abs_neg]))
    rw [div_neg, ← sub_eq_add_neg] at neg
    rw [sub_div, add_div, add_div, abs_lt]
    simp only [sub_div] at pos neg
    constructor <;> linarith
  · intro ε he
    refine ⟨1, one_pos, ?_⟩
    intro t ht _
    simp only [zero_add, add_zero, sub_zero]
    rw [show ((1/2 + t)*a + (1/2 - t)*b - (1/2*a + 1/2*b))/t = a-b from
      (div_eq_iff (abs_pos.mp ht)).mpr (by ring), sub_self, abs_zero]
    exact he

assert_no_sorry phase_unit
assert_no_sorry mixture
assert_no_sorry visibility
assert_no_sorry signed_record
assert_no_sorry deficit
assert_no_sorry maximal_iff
assert_no_sorry fringe
assert_no_sorry transfer

end ReciprocalSeam.TwoRoutes
