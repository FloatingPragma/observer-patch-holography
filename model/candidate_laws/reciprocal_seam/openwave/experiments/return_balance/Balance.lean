import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ReturnBalance

/-- The charge unit and the two weak readings on the identified outgoing pair.
All charges use the same vacancy and the same orientation. -/
theorem balance (c₁ c₂ c₃ u l d : ℝ)
    (upper : u = 0) (h₁₂ : c₁ = c₂) (h₂₃ : c₂ = c₃)
    (first : |3 * c₁| = |l|) (second : |4 * c₁| = |c₁ - l|)
    (nonzero : l ≠ 0) (additive : d = u + l) :
    l = -3 * c₁ ∧ d = l ∧ 3 * c₂ = -d ∧ 3 * c₃ = -d ∧
      u ≠ d / 2 ∧ l ≠ d / 2 := by
  have sign : l = -3 * c₁ := by
    rcases abs_eq_abs.mp first with pos | neg
    · rcases abs_eq_abs.mp second with h | h <;> linarith
    · linarith
  have hd : d = l := by linarith
  refine ⟨sign, hd, by linarith, by linarith, ?_, ?_⟩ <;>
    intro half <;> apply nonzero <;> linarith

/-- Difference between the two real response coordinates, squared. -/
theorem scalar_identity (a b : ℝ) :
    1 + ((2 * a^2 - 1) + (2 * b^2 - 1)) / 2 - 2 * a * b = (a - b)^2 := by
  ring

/-- Sum of the two oppositely displaced profiles. -/
def symmetric (f : ℝ → ℝ) (a x : ℝ) : ℝ := f (x - a) + f (x + a)

theorem symmetric_abs (f : ℝ → ℝ) (a : ℝ) :
    symmetric f |a| = symmetric f a := by
  funext x
  rcases le_total 0 a with h | h
  · rw [abs_of_nonneg h]
  · simp only [symmetric, abs_of_nonpos h, sub_neg_eq_add, ← sub_eq_add_neg, add_comm]

/-- At the last support point shifted by the larger magnitude, only
one translated copy contributes. No positivity assumption on f is needed. -/
theorem distinguish_ordered (f : ℝ → ℝ) (M a b : ℝ)
    (last : f M ≠ 0) (tail : ∀ x > M, f x = 0) (lt : |b| < |a|) :
    symmetric f a ≠ symmetric f b := by
  rw [← symmetric_abs f a, ← symmetric_abs f b]
  intro same
  have h := congrFun same (M + |a|)
  have hb := abs_nonneg b
  unfold symmetric at h
  rw [add_sub_cancel_right, tail (M + |a| + |a|) (by linarith),
      tail (M + |a| - |b|) (by linarith), tail (M + |a| + |b|) (by linarith)] at h
  exact last (by linarith)

/-- A nonzero finitely supported real profile identifies the translation
magnitude exactly from the symmetrized profile. -/
theorem finite_support (f : ℝ → ℝ) (s : Finset ℝ)
    (support : ∀ x, x ∈ s ↔ f x ≠ 0) (occupied : s.Nonempty) (a b : ℝ) :
    symmetric f a = symmetric f b ↔ |a| = |b| := by
  let M := s.max' occupied
  have last : f M ≠ 0 := (support M).mp (s.max'_mem occupied)
  have tail : ∀ x > M, f x = 0 := by
    intro x hx
    by_contra hn
    exact (not_le.mpr hx) (s.le_max' x ((support x).mpr hn))
  constructor
  · intro same
    rcases lt_trichotomy |a| |b| with lt | eq | gt
    · exact (distinguish_ordered f M b a last tail lt same.symm).elim
    · exact eq
    · exact (distinguish_ordered f M a b last tail gt same).elim
  · intro eq
    rw [← symmetric_abs f a, ← symmetric_abs f b, eq]

end ReciprocalSeam.ReturnBalance

#print axioms ReciprocalSeam.ReturnBalance.balance
#print axioms ReciprocalSeam.ReturnBalance.scalar_identity
#print axioms ReciprocalSeam.ReturnBalance.finite_support
