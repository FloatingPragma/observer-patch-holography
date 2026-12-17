import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Squared ranges after two free visits, in units of b². The carrier
calibration, the two ordered locations on each shot and the rule for
averaging their squared ranges are hypotheses of this experiment. -/
namespace ReciprocalSeamV4.FreeRanges

open Matrix

/-- Distances from 846 to 3545, 5139, 5145 and 209, squared. -/
noncomputable def radial : Fin 4 → ℝ := ![4, 8, 16, 6]

noncomputable def between : Matrix (Fin 4) (Fin 4) ℝ :=
  !![0, 2, 12, 4; 2, 0, 8, 2; 12, 8, 0, 10; 4, 2, 10, 0]

noncomputable def gram : Matrix (Fin 4) (Fin 4) ℝ :=
  Matrix.of fun i j => (radial i + radial j - between i j) / 2

noncomputable def dual : Matrix (Fin 4) (Fin 4) ℝ :=
  (1/6 : ℝ) • !![16, -18, 2, 8; -18, 24, -3, -12; 2, -3, 1, 1; 8, -12, 1, 8]

set_option maxHeartbeats 800000 in
theorem inverse : gram * dual = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp only [Matrix.mul_apply, Fin.sum_univ_succ, Finset.univ_eq_empty,
      Finset.sum_empty, gram, dual, radial, between, Matrix.of_apply,
      Matrix.smul_apply, smul_eq_mul, Matrix.cons_val_zero, Matrix.cons_val_succ,
      Matrix.cons_val_zero', Matrix.cons_val_succ'] <;>
    norm_num [Matrix.one_apply]

/-- Translate the first point to the origin. No four displacement
vectors in Euclidean three-space give these ten squared ranges. -/
theorem noThree (x : Matrix (Fin 4) (Fin 3) ℝ)
    (r : ∀ i, ∑ k, x i k ^ 2 = radial i)
    (d : ∀ i j, ∑ k, (x i k - x j k)^2 = between i j) : False := by
  have g : gram = x * x.transpose := by
    ext i j
    simp only [gram, Matrix.of_apply, Matrix.mul_apply, Matrix.transpose_apply,
      ← r, ← d, Fin.sum_univ_three]
    ring
  have bound := (Matrix.rank_mul_le_left gram dual).trans
    (g.symm ▸ (show (x * x.transpose).rank ≤ 3 from
      (Matrix.rank_mul_le_left x x.transpose).trans x.rank_le_width))
  rw [inverse, Matrix.rank_one, Fintype.card_fin] at bound
  exact (by decide : ¬ (4 : ℕ) ≤ 3) bound

/-- Increments of the mean and difference determine both axial
increments. For the two transverse readings use the same identity. -/
theorem decomposition (p q y z : ℝ) :
    (3*p^2 + (y-z)^2 + 3*q^2 + (y+z)^2)/2 =
    3*((p+q)/2)^2 + y^2 + z^2 + 3*((p-q)/2)^2 := by ring

assert_no_sorry inverse
assert_no_sorry noThree
assert_no_sorry decomposition
end ReciprocalSeamV4.FreeRanges
