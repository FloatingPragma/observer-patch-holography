import Mathlib

namespace ReciprocalSeam.ForcedStep

/-! # A circulation on one simple cycle is a multiple of the walk

A face whose boundary is one simple cycle of `n` seams meets `n` owners. Number the seams
along the face's walk by `ZMod n`. Let `σ i` be `1` where seam `i` is stored along the walk
and `-1` where it is stored against it. Then `σ` is the face's column of the curl. Seam `i`
enters owner `i + 1` and seam `i + 1` leaves it, so the outward sum of a column `x` at that
owner is `σ (i + 1) * x (i + 1) - σ i * x i`. The owners off the cycle meet no seam of the
face and give no equation.
-/

/-- Gauss at every owner of the cycle forces the face's seam write to a multiple of the walk. -/
theorem gauss_forces_the_walk {n : ℕ} [NeZero n] (σ x : ZMod n → ℚ)
    (hσ : ∀ i, σ i = 1 ∨ σ i = -1)
    (gauss : ∀ i, σ (i + 1) * x (i + 1) - σ i * x i = 0) :
    ∃ l : ℚ, ∀ i, x i = l * σ i := by
  have step : ∀ i, σ (i + 1) * x (i + 1) = σ i * x i := fun i => by linarith [gauss i]
  have const : ∀ k : ℕ, σ (k : ZMod n) * x (k : ZMod n) = σ 0 * x 0 := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      push_cast
      rw [step, ih]
  refine ⟨σ 0 * x 0, fun i => ?_⟩
  have h := const i.val
  rw [ZMod.natCast_zmod_val] at h
  rcases hσ i with hi | hi <;> rw [hi] at h ⊢ <;> linarith

/-- The face read of a step that leaves every potential field at rest is a multiple of the walk.

The row `y` of the face read meets the potential field of owner `i + 1` in
`σ (i + 1) * y (i + 1) - σ i * y i`, the same expression as the outward sum of a column. -/
theorem rest_forces_the_walk {n : ℕ} [NeZero n] (σ y : ZMod n → ℚ)
    (hσ : ∀ i, σ i = 1 ∨ σ i = -1)
    (rest : ∀ i, σ (i + 1) * y (i + 1) - σ i * y i = 0) :
    ∃ l : ℚ, ∀ i, y i = l * σ i :=
  gauss_forces_the_walk σ y hσ rest

/-- Every multiple of the walk keeps Gauss at every owner of the cycle. -/
theorem the_walk_keeps_gauss {n : ℕ} (σ : ZMod n → ℚ) (hσ : ∀ i, σ i = 1 ∨ σ i = -1)
    (l : ℚ) (i : ZMod n) :
    σ (i + 1) * (l * σ (i + 1)) - σ i * (l * σ i) = 0 := by
  have sq : ∀ j, σ j * σ j = 1 := fun j => by rcases hσ j with h | h <;> rw [h] <;> norm_num
  linear_combination l * sq (i + 1) - l * sq i

end ReciprocalSeam.ForcedStep
