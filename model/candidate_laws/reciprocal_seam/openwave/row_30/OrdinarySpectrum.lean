import Mathlib

namespace ReciprocalSeam.OrdinarySpectrum

open scoped BigOperators

/-- A time-homogeneous linear comparison of finite sharp material records.
Every off-diagonal transition consumes a nonrenewable resource. No nonreal
spectral weight can appear in an observed mode of this comparison. -/
theorem weight_eq_diagonal {Record : Type*} [Fintype Record] [DecidableEq Record]
    (potential : Record → ℕ) (kernel : Record → Record → ℝ)
    (decrease : ∀ x y, x ≠ y → kernel x y ≠ 0 → potential y < potential x)
    (read : Record → ℂ) (weight : ℂ)
    (mode : ∀ x, (∑ y, (kernel x y : ℂ) * read y) = weight * read x)
    {start : Record} (visible : read start ≠ 0) :
    ∃ x, weight = (kernel x x : ℂ) := by
  let hasRank : ℕ → Prop := fun n => ∃ x, potential x = n ∧ read x ≠ 0
  have existsRank : ∃ n, hasRank n := ⟨potential start, start, rfl, visible⟩
  obtain ⟨x, hx, nonzero⟩ := Nat.find_spec existsRank
  have zeroBelow (y : Record) (below : potential y < potential x) : read y = 0 := by
    by_contra h
    have atleast := Nat.find_min' existsRank (show hasRank (potential y) from ⟨y, rfl, h⟩)
    omega
  refine ⟨x, mul_right_cancel₀ nonzero ?_⟩
  calc
    weight * read x = ∑ y, (kernel x y : ℂ) * read y := (mode x).symm
    _ = (kernel x x : ℂ) * read x := by
      apply Finset.sum_eq_single x
      · intro y _ neq
        by_cases h : kernel x y = 0
        · simp [h]
        · rw [zeroBelow y (decrease x y neq.symm h), mul_zero]
      · intro missing
        exact (missing (Finset.mem_univ x)).elim

theorem ordinary_spectrum_real {Record : Type*} [Fintype Record] [DecidableEq Record]
    (potential : Record → ℕ) (kernel : Record → Record → ℝ)
    (decrease : ∀ x y, x ≠ y → kernel x y ≠ 0 → potential y < potential x)
    (read : Record → ℂ) (weight : ℂ)
    (mode : ∀ x, (∑ y, (kernel x y : ℂ) * read y) = weight * read x)
    {start : Record} (visible : read start ≠ 0) :
    weight.im = 0 := by
  obtain ⟨x, hx⟩ := weight_eq_diagonal potential kernel decrease read weight mode visible
  rw [hx, Complex.ofReal_im]

end ReciprocalSeam.OrdinarySpectrum
