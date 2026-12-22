import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic.NormNum

namespace OPH.MamenasVisser.XShortExposure

/-- An open interval of seven retained marked address and signed-link words. -/
abbrev Word := Fin 7

def laplacian (span : ℕ) : Matrix Word Word ℚ := fun i j =>
  if i = j then
    (if i.val + span < 7 then 1 else 0) + (if span ≤ i.val then 1 else 0)
  else if i.val + span = j.val ∨ j.val + span = i.val then -1 else 0

/-- The center-to-distance-two single generator entry vanishes for the
nearest guide. Its square counts the single intermediate marked word on
each side of the center. The range-two term has a direct entry on each side. -/
theorem distance_two_paths :
    laplacian 1 5 3 = 0 ∧ laplacian 1 1 3 = 0 ∧
    (laplacian 1 * laplacian 1) 5 3 = 1 ∧
    (laplacian 1 * laplacian 1) 1 3 = 1 ∧
    laplacian 2 5 3 = -1 ∧ laplacian 2 1 3 = -1 := by
  simp only [Matrix.mul_apply, Fin.sum_univ_succ, Fin.sum_univ_zero]
  norm_num [laplacian, Fin.ext_iff, Fin.val_succ, Fin.val_zero]

def nearGuide : Matrix Word Word ℚ := fun i j => (7 / 12) * laplacian 1 i j

def directGuide : Matrix Word Word ℚ :=
  fun i j => (7 / 32) * (laplacian 1 i j + laplacian 2 i j)

/-- Coefficients of the first nonzero powers in the two-sided terminal rates,
obtained by squaring the first nonzero exponential amplitude terms. -/
theorem leading_rate_coefficients :
    nearGuide 5 3 = 0 ∧ nearGuide 1 3 = 0 ∧
    (((nearGuide * nearGuide) 5 3 / 2)^2 +
      ((nearGuide * nearGuide) 1 3 / 2)^2) = 2401 / 41472 ∧
    (directGuide 5 3)^2 + (directGuide 1 3)^2 = 49 / 512 := by
  simp only [Matrix.mul_apply, Fin.sum_univ_succ, Fin.sum_univ_zero]
  norm_num [nearGuide, directGuide, laplacian, Fin.ext_iff, Fin.val_succ, Fin.val_zero]

end OPH.MamenasVisser.XShortExposure
