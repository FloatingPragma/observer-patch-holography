import Mathlib.Data.Real.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.LinearAlgebra.Matrix.Diagonal
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Reciprocity of the step. For all unit loop launches at once let U contain
electric face coefficients and V the magnetic record times the step.
A is the diagonal face area. K = -h² A⁻¹ Cᵀ C.
-/
set_option autoImplicit false

namespace RingReturn

open Matrix
variable {I : Type*} [Fintype I] [DecidableEq I]

/-- The two-stage recurrence preserves weighted reciprocity of the
entire magnetic response. The commutation assertions use the common
unit launch and zero initial magnetic data. -/
theorem paired (A K : Matrix I I ℝ) (U V : ℕ → Matrix I I ℝ)
    (symm : A*K = K.transpose*A)
    (first : U 0 = 1) (still : V 0 = 0)
    (advance : ∀ n, V (n+1) = V n + K*U n)
    (update : ∀ n, U (n+1) = U n + V (n+1)) (n : ℕ) :
    A * U n = (U n).transpose * A ∧ A * V n = (V n).transpose * A ∧
    K * U n = U n * K ∧ K * V n = V n * K := by
  induction n with
  | zero => simp [first, still]
  | succ n ih =>
    obtain ⟨u, v, cu, cv⟩ := ih
    have ku : A * (K * U n) = (K * U n).transpose * A := by
      rw [cu, ← mul_assoc, u, mul_assoc, symm, ← mul_assoc, ← transpose_mul, ← cu]
    have vv : A * V (n+1) = (V (n+1)).transpose * A := by
      rw [advance, mul_add, transpose_add, add_mul, v, ku]
    have cc : K * V (n+1) = V (n+1) * K := by
      rw [advance, mul_add, add_mul, cv, mul_assoc, cu]
    refine ⟨?_, vv, ?_, cc⟩
    · rw [update, mul_add, transpose_add, add_mul, u, vv]
    · rw [update, mul_add, add_mul, cu, cc]

/-- A nonzero paired reading determines an area ratio independently
of the initial and remote clock phases. -/
theorem ratio (m : I → ℝ) (V : Matrix I I ℝ)
    (pair : diagonal m * V = V.transpose * diagonal m)
    (i j : I) (positive : 0 < m i) (seen : V j i ≠ 0) :
    V i j / V j i = m j / m i := by
  have h := congrArg (fun b : Matrix I I ℝ => b i j) pair
  simp only [diagonal_mul, mul_diagonal, transpose_apply] at h
  apply (div_eq_div_iff seen positive.ne').mpr
  rw [mul_comm, h, mul_comm]

assert_no_sorry paired
assert_no_sorry ratio
#print axioms paired
#print axioms ratio

end RingReturn
