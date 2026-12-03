import Mathlib.Tactic
import Mathlib.Data.Fintype.Pigeonhole

namespace ReciprocalSeam.WorkSpectrum

/-- Four consecutive settings land in three windows of diameter at most w. -/
theorem slope_bound (slope w : ℝ) (window : Fin 4 → Fin 3)
    (same_window : ∀ i j, window i = window j →
      |slope * ((i.val : ℝ) - (j.val : ℝ))| ≤ w) :
    |slope| ≤ w := by
  obtain ⟨i, j, ne, eq⟩ := Fintype.exists_ne_map_eq_of_card_lt window (by decide)
  have gap : (1 : ℝ) ≤ |(i.val : ℝ) - (j.val : ℝ)| := by
    fin_cases i <;> fin_cases j <;> first | exact (ne rfl).elim | norm_num
  have bound := same_window i j eq
  rw [abs_mul] at bound
  calc
    |slope| = |slope| * 1 := (mul_one _).symm
    _ ≤ |slope| * |(i.val : ℝ) - (j.val : ℝ)| :=
      mul_le_mul_of_nonneg_left gap (abs_nonneg _)
    _ ≤ w := bound

/-- Use x = site gaps and y = bond half-gaps minus site gaps.
The intercept cancels between the two tagged readings. -/
theorem energy_span (u v w d x y x' y' dx dy : ℝ)
    (hu : |u| ≤ w) (hv : |v| ≤ w)
    (hx : |x - x'| ≤ dx) (hy : |y - y'| ≤ dy) :
    |(d + u*x + v*y) - (d + u*x' + v*y')| ≤ w * (dx + dy) := by
  have nonneg : 0 ≤ w := (abs_nonneg u).trans hu
  rw [show d + u*x + v*y - (d + u*x' + v*y') = u*(x-x') + v*(y-y') by ring]
  calc
    |u*(x-x') + v*(y-y')| ≤ |u*(x-x')| + |v*(y-y')| := abs_add_le _ _
    _ ≤ w*dx + w*dy := by
      rw [abs_mul, abs_mul]
      exact add_le_add (mul_le_mul hu hx (abs_nonneg _) nonneg)
        (mul_le_mul hv hy (abs_nonneg _) nonneg)
    _ = w*(dx+dy) := (mul_add _ _ _).symm

end ReciprocalSeam.WorkSpectrum
