import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith

/-! Consequences of a fixed-aperture normalized area comparison and coarea.
The caller's clock and transponder counts are not assumed to be geometric. -/
namespace OPH.SourceAperture

open MeasureTheory Set

/-- Adjacent shells can have arbitrary positive, unequal proper thicknesses. -/
theorem shells {A V : ℝ → ℝ} {a b c : ℝ}
    (ha : 0 ≤ a) (hab : a < b) (hbc : b < c)
    (ratio : ∀ {x y : ℝ}, a ≤ x → x ≤ y → y ≤ c → x^2*A y ≤ y^2*A x)
    (i₁ : IntervalIntegrable A volume a b) (i₂ : IntervalIntegrable A volume b c)
    (v₁ : V b - V a = ∫ r in a..b, A r) (v₂ : V c - V b = ∫ r in b..c, A r) :
    (V c - V b)*(b^3-a^3) ≤ (V b - V a)*(c^3-b^3) := by
  have hb : 0 < b := lt_of_le_of_lt ha hab
  have hb₂ : 0 < b^2 := sq_pos_of_pos hb
  let k := A b / b^2
  have coeff (r : ℝ) : k*r^2*b^2 = r^2*A b := by dsimp [k]; field_simp
  have left (r : ℝ) (hr : r ∈ Icc a b) : k*r^2 ≤ A r := by
    apply (le_of_mul_le_mul_right (a := b^2) ?_ hb₂)
    rw [coeff, mul_comm (A r)]
    exact ratio hr.1 hr.2 hbc.le
  have right (r : ℝ) (hr : r ∈ Icc b c) : A r ≤ k*r^2 := by
    apply (le_of_mul_le_mul_right (a := b^2) ?_ hb₂)
    rw [coeff, mul_comm (A r)]
    exact ratio hab.le hr.1 hr.2
  have hcont : Continuous (fun r : ℝ => k*r^2) := continuous_const.mul (continuous_id.pow 2)
  have lb := intervalIntegral.integral_mono_on (μ := volume) hab.le
    (hcont.intervalIntegrable _ _) i₁ left
  have ub := intervalIntegral.integral_mono_on (μ := volume) hbc.le
    i₂ (hcont.intervalIntegrable _ _) right
  have integral (x y : ℝ) : (∫ r in x..y, k*r^2) = k*((y^3-x^3)/3) := by
    rw [intervalIntegral.integral_const_mul, integral_pow]
    norm_num
  rw [← v₁, integral] at lb
  rw [← v₂, integral] at ub
  have w₁ : 0 ≤ b^3-a^3 := sub_nonneg.mpr (by gcongr)
  have w₂ : 0 ≤ c^3-b^3 := sub_nonneg.mpr (by gcongr)
  calc
    _ ≤ (k*((c^3-b^3)/3))*(b^3-a^3) := mul_le_mul_of_nonneg_right ub w₁
    _ = (k*((b^3-a^3)/3))*(c^3-b^3) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right lb w₂

/-- An exact plateau precludes subsequent growth for every strictly increasing
proper-radius assignment. A common offset in volume cancels. -/
theorem plateau {x y z a b c : ℝ} (ha : 0 ≤ a) (hab : a < b)
    (bound : (z-y)*(b^3-a^3) ≤ (y-x)*(c^3-b^3)) (same : x = y) : z ≤ y := by
  have weight : 0 < b^3 - a^3 := sub_pos.mpr (by gcongr)
  subst x
  simp only [sub_self, zero_mul] at bound
  by_contra! later
  exact (not_lt_of_ge bound) (mul_pos (sub_pos.mpr later) weight)

/-- For r = k t, the cubic factors at t=2,3,4 reduce to 19 and 37.
An unknown common additive volume offset has been removed from x,y,z. -/
theorem allowance {x y z ε : ℝ} (bound : 19*(z-y) ≤ 37*(y-x))
    (xlo : 14-ε ≤ x) (yhi : y ≤ 14+ε) (zlo : 35-ε ≤ z) : 399/112 ≤ ε := by
  linarith

end OPH.SourceAperture
