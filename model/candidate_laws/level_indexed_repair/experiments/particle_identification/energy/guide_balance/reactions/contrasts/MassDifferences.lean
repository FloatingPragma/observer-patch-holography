import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace LevelIndexedRepair.GuideRecoil

/-- x and y are successive projected terminal proper-velocity differences. -/
def determinant (x y : ℝ) := x^2 + x*y + y^2

theorem determinant_pos {x y : ℝ} (h : x ≠ 0 ∨ y ≠ 0) :
    0 < determinant x y := by
  unfold determinant
  rcases h with hx | hy
  · nlinarith [sq_pos_of_ne_zero hx, sq_nonneg (x + 2*y)]
  · nlinarith [sq_pos_of_ne_zero hy, sq_nonneg (2*x + y)]

/-- L and S are the signed, independently calibrated impulse contrasts of the
long and short guide. The conditions on them are physical premises. -/
theorem recover_differences {a b x y L S : ℝ} (h : x ≠ 0 ∨ y ≠ 0)
    (long : L = x*a - y*b) (short : S = (x+y)*a + x*b) :
    (x*L + y*S) / determinant x y = a ∧
    (x*S - (x+y)*L) / determinant x y = b := by
  have hp := ne_of_gt (determinant_pos h)
  rw [long, short]
  constructor <;> apply (div_eq_iff hp).2 <;> unfold determinant <;> ring

/-- Worst-case errors for the two recovered mass differences when velocities
are calibrated exactly. L and S errors can be dependent. -/
theorem error_bounds {x y dL dS eL eS : ℝ} (h : x ≠ 0 ∨ y ≠ 0)
    (long : |dL| ≤ eL) (short : |dS| ≤ eS) :
    |(x*dL + y*dS) / determinant x y| ≤
      (|x| * eL + |y| * eS) / determinant x y ∧
    |(x*dS - (x+y)*dL) / determinant x y| ≤
      (|x| * eS + |x+y| * eL) / determinant x y := by
  have hp := determinant_pos h
  simp only [abs_div, abs_of_pos hp]
  constructor
  · apply (div_le_div_iff_of_pos_right hp).2
    calc
      _ ≤ |x*dL| + |y*dS| := abs_add_le _ _
      _ ≤ _ := by
        rw [abs_mul, abs_mul]
        exact add_le_add (mul_le_mul_of_nonneg_left long (abs_nonneg _))
          (mul_le_mul_of_nonneg_left short (abs_nonneg _))
  · apply (div_le_div_iff_of_pos_right hp).2
    calc
      _ ≤ |x*dS| + |(x+y)*dL| := abs_sub _ _
      _ ≤ _ := by
        rw [abs_mul, abs_mul]
        exact add_le_add (mul_le_mul_of_nonneg_left short (abs_nonneg _))
          (mul_le_mul_of_nonneg_left long (abs_nonneg _))

end LevelIndexedRepair.GuideRecoil
