import Mathlib

namespace OPH.MamenasVisser.SharedGapPolarization

/-- A nonzero longitudinal reading on either member of a two-mode span
leaves at most one independent transverse direction in that span. -/
theorem transverse_coefficients {F : Type*} [Field F]
    (first second x y : F) (resolved : first ≠ 0)
    (transverse : first * x + second * y = 0) :
    (x, y) = (y * (-(second / first)), y) := by
  apply Prod.ext
  · change x = y * (-(second / first))
    apply mul_left_cancel₀ resolved
    calc
      first * x = -(second * y) := eq_neg_of_add_eq_zero_left transverse
      _ = first * (y * (-(second / first))) := by
        field_simp
  · rfl

/-- A positive measured lower bound on the sum of longitudinal weights
prevents simultaneous transverse readings at that direction. -/
theorem positive_longitudinal_bound {a b lower : ℝ}
    (positive : 0 < lower) (bound : lower ≤ a + b) :
    ¬ (a = 0 ∧ b = 0) := by
  rintro ⟨rfl, rfl⟩
  linarith

end OPH.MamenasVisser.SharedGapPolarization
