import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The code-space effects and common preparation across settings are
calibrations. This file checks the inversion and the consequence for the
two-outcome law of calibrated Pauli analysers. -/

namespace ReciprocalSeam.WingRecords

noncomputable section

open Matrix

abbrev Table := Matrix (Fin 4) (Fin 4) ℝ

/-- Rows I,z,y,m on the ordered basis I,X,Y,Z. -/
def E : Table := !![1, 0, 0, 0;
    1/2, 0, 0, 1/2;
    1/2, 0, -1/2, 0;
    3/8, -1/4, -1/4, -1/8]

def D : Table := !![1, 0, 0, 0;
    1, -1, 2, -4;
    1, 0, -2, 0;
    -1, 2, 0, 0]

theorem decoder : D * E = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [D, E, Matrix.mul_apply, Matrix.one_apply, Fin.sum_univ_succ]

/-- R contains joint hit moments including the marginal row and column
and normalization. Both wings use the same local effect calibration. -/
theorem recover (R T : Table) (cal : R = E * T * Eᵀ) :
    D * R * Dᵀ = T := by
  rw [cal, ← Matrix.mul_assoc, ← Matrix.mul_assoc, decoder, Matrix.one_mul,
    Matrix.mul_assoc, ← Matrix.transpose_mul, decoder, Matrix.transpose_one, Matrix.mul_one]

def singlet : Table := Matrix.diagonal ![1, -1, -1, -1]

/-- Twice the Pauli coefficients of a directional outcome effect. -/
def axis (u : Fin 3 → ℝ) (a : ℝ) : Fin 4 → ℝ :=
  ![1, a*u 0, a*u 1, a*u 2]

def joint (T : Table) (u v : Fin 3 → ℝ) (a b : ℝ) : ℝ :=
  (axis u a ⬝ᵥ (T *ᵥ axis v b)) / 4

/-- The polynomial identity holds for all vectors. Its probability
interpretation uses unit vectors and outcome signs ±1. -/
theorem binary_law (R T : Table) (cal : R = E * T * Eᵀ)
    (observed : D * R * Dᵀ = singlet) (u v : Fin 3 → ℝ) (a b : ℝ) :
    joint T u v a b = (1 - a*b*(u ⬝ᵥ v)) / 4 := by
  rw [recover R T cal] at observed
  rw [observed]
  simp [joint, singlet, axis, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
    Matrix.diagonal_apply]
  ring

theorem row_bound (i : Fin 4) : ∑ k, |D i k| ≤ 8 := by
  fin_cases i <;> norm_num [D, Fin.sum_univ_succ]

private theorem left_error {M : Table} {ε : ℝ} (he : 0 ≤ ε)
    (err : ∀ i j, |M i j| ≤ ε) (i j : Fin 4) : |(D * M) i j| ≤ 8*ε := by
  rw [Matrix.mul_apply]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  refine (Finset.sum_le_sum (g := fun k => |D i k| * ε) ?_).trans ?_
  · intro k _
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (err k j) (abs_nonneg _)
  · rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (row_bound i) he

/-- Entrywise error in the raw table, with exact effect calibration. -/
theorem error_bound (R T : Table) {ε : ℝ} (he : 0 ≤ ε)
    (err : ∀ i j, |R i j - (E * T * Eᵀ) i j| ≤ ε) (i j : Fin 4) :
    |(D * R * Dᵀ) i j - T i j| ≤ 64 * ε := by
  let M := R - E * T * Eᵀ
  have left : ∀ k l, |(D * M)ᵀ k l| ≤ 8 * ε :=
    fun k l => left_error (M := M) he err l k
  have result := left_error (M := (D * M)ᵀ)
    (mul_nonneg (by norm_num) he) left j i
  rw [← Matrix.transpose_apply (D * (D * M)ᵀ) i j, Matrix.transpose_mul,
    Matrix.transpose_transpose] at result
  unfold M at result
  rw [Matrix.mul_sub, Matrix.sub_mul, recover _ T rfl, Matrix.sub_apply,
    ← mul_assoc, show (8 : ℝ) * 8 = 64 by norm_num] at result
  exact result

assert_no_sorry decoder
assert_no_sorry recover
assert_no_sorry binary_law
assert_no_sorry error_bound

end
end ReciprocalSeam.WingRecords
