import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Uniform recovery from one observer's coherent time slots.
The finite test verifies the singular-value and clock conditions separately. -/
namespace ReciprocalSeam.BranchMeter

noncomputable section

open scoped Matrix

variable {n m : Type} [Fintype n] [DecidableEq n] [Fintype m]

/-- The known slot map Y can be undone on its range with a common
amplitude s. A physical filter also needs this scaled inverse to contract. -/
theorem recover (Y : Matrix m n ℂ) (s : ℂ)
    (h : IsUnit (Yᴴ * Y).det) :
    (s • ((Yᴴ * Y)⁻¹ * Yᴴ)) * Y = s • (1 : Matrix n n ℂ) := by
  rw [Matrix.smul_mul, Matrix.mul_assoc, Matrix.nonsing_inv_mul _ h]

/-- The same apparatus works before choosing which modal question to ask. -/
theorem all_questions (Y : Matrix m n ℂ) (M : Matrix n m ℂ)
    (s : ℂ) (h : M * Y = s • (1 : Matrix n n ℂ))
    (Q : Matrix n n ℂ) :
    (M * Y)ᴴ * Q * (M * Y) = (star s * s) • Q := by
  rw [h, Matrix.conjTranspose_smul, Matrix.conjTranspose_one,
    smul_mul_assoc, one_mul, mul_smul_comm, mul_one, smul_smul]
  rw [mul_comm s (star s)]

omit [DecidableEq n] in
/-- Entropy first variation on the seven reports and a fixed miss.
The affine log probability at the reference is a hypothesis. -/
theorem reported_slope (p e logp : n → ℝ) (gain beta offset : ℝ)
    (normalized : ∑ i, p i = 0)
    (reference : ∀ i, logp i = offset - beta * e i) :
    ∑ i, -(gain * p i) * (1 + logp i) =
      gain * beta * ∑ i, p i * e i := by
  calc
    _ = ∑ i, ((gain * beta) * (p i * e i) - (gain * (1 + offset)) * p i) := by
      apply Finset.sum_congr rfl
      intro i _
      rw [reference]
      ring
    _ = _ := by rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
                    normalized, mul_zero, sub_zero]

assert_no_sorry recover
assert_no_sorry all_questions
assert_no_sorry reported_slope

end

end ReciprocalSeam.BranchMeter
