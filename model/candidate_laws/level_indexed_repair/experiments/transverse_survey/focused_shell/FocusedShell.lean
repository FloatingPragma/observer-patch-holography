import Mathlib.Analysis.Convex.Function
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

/-! Shell-area bounds conditional on a common proper radial parameter, optical
focusing before a caustic, an area measure, and the stated coarea readout.
These implications make no assumption that the area increases outward. -/
namespace OPH.FocusedShell

open MeasureTheory Set

/-- Nonnegative concave ray amplitude vanishing at the centre gives
a nonincreasing normalized area, allowing a radius-independent ray weight. -/
theorem ray_ratio {f : ℝ → ℝ} {L k x y : ℝ} (hk : 0 ≤ k)
    (hf : ConcaveOn ℝ (Icc 0 L) f) (hzero : f 0 = 0)
    (hn : ∀ r ∈ Icc 0 L, 0 ≤ f r)
    (hx : 0 ≤ x) (hxy : x ≤ y) (hyL : y ≤ L) :
    x^2 * (k * f y^2) ≤ y^2 * (k * f x^2) := by
  have hy := hx.trans hxy
  rcases eq_or_lt_of_le hy with h | hy'
  · have hx0 : x = 0 := le_antisymm (hxy.trans h.ge) hx
    simp [hx0, ← h]
  have hfrac : x/y ≤ 1 := (div_le_one hy').mpr hxy
  have hconc := hf.2 (show (0 : ℝ) ∈ Icc 0 L from ⟨le_rfl, hy.trans hyL⟩)
    (show y ∈ Icc 0 L from ⟨hy, hyL⟩) (sub_nonneg.mpr hfrac)
    (div_nonneg hx hy) (show 1 - x/y + x/y = 1 by ring)
  simp only [smul_eq_mul, hzero, mul_zero, zero_add, div_mul_cancel₀ _ hy'.ne'] at hconc
  have hcross : x * f y ≤ y * f x := by
    calc
      x * f y = (x/y * f y) * y := by field_simp
      _ ≤ f x * y := mul_le_mul_of_nonneg_right hconc hy
      _ = y * f x := mul_comm _ _
  have hsquare := (sq_le_sq₀ (mul_nonneg hx (hn y ⟨hy,hyL⟩))
    (mul_nonneg hy (hn x ⟨hx,hxy.trans hyL⟩))).mpr hcross
  calc
    _ = k * (x * f y)^2 := by ring
    _ ≤ k * (y * f x)^2 := mul_le_mul_of_nonneg_left hsquare hk
    _ = _ := by ring

/-- The same comparison for the total area over a fixed positive angular
measure. Ray-dependent multiplicities or weights may be included in J. -/
theorem angular_ratio {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    {J : Ω → ℝ → ℝ} {x y : ℝ}
    (hx : Integrable (fun u => J u x) μ) (hy : Integrable (fun u => J u y) μ)
    (ray : ∀ᵐ u ∂μ, x^2 * J u y ≤ y^2 * J u x) :
    x^2 * (∫ u, J u y ∂μ) ≤ y^2 * (∫ u, J u x ∂μ) := by
  have H := integral_mono_ae (hy.const_mul (x^2)) (hx.const_mul (y^2)) ray
  simpa only [integral_const_mul] using H

private theorem square_integral (c a b : ℝ) :
    (∫ r in a..b, c * r^2) = c * ((b^3-a^3)/3) := by
  rw [intervalIntegral.integral_const_mul, integral_pow]
  norm_num

/-- Difference of proper volumes equals the integral of the same measured
area. The outer average gives a lower bound, the inner average an upper
bound, with exact factors even when radius R is past a maximum of A. -/
theorem area_bracket {A V : ℝ → ℝ} {R h : ℝ} (hpos : 0 < h) (hR : h ≤ R)
    (ratio : ∀ {x y : ℝ}, 0 ≤ x → x ≤ y → y ≤ R+h → x^2*A y ≤ y^2*A x)
    (ileft : IntervalIntegrable A volume (R-h) R)
    (iright : IntervalIntegrable A volume R (R+h))
    (left : V R - V (R-h) = ∫ r in (R-h)..R, A r)
    (right : V (R+h) - V R = ∫ r in R..(R+h), A r) :
    (V (R+h) - V R) / (h * (1 + h/R + h^2/(3*R^2))) ≤ A R ∧
    A R ≤ (V R - V (R-h)) / (h * (1 - h/R + h^2/(3*R^2))) := by
  have hr : 0 < R := hpos.trans_le hR
  have r2 : 0 < R^2 := sq_pos_of_pos hr
  let c := A R / R^2
  have coeff (r : ℝ) : (c*r^2)*R^2 = r^2*A R := by dsimp [c]; field_simp
  have left_point (r : ℝ) (hmem : r ∈ Icc (R-h) R) : c*r^2 ≤ A r := by
    apply (le_of_mul_le_mul_right (a := R^2) ?_ r2)
    rw [coeff, mul_comm (A r)]
    exact ratio ((sub_nonneg.mpr hR).trans hmem.1) hmem.2 (by linarith)
  have right_point (r : ℝ) (hmem : r ∈ Icc R (R+h)) : A r ≤ c*r^2 := by
    apply (le_of_mul_le_mul_right (a := R^2) ?_ r2)
    rw [coeff, mul_comm (A r)]
    exact ratio hr.le hmem.1 hmem.2
  have continuous : Continuous (fun r : ℝ => c*r^2) :=
    continuous_const.mul (continuous_id.pow 2)
  have lb := intervalIntegral.integral_mono_on (μ := volume) (show R-h ≤ R by linarith)
    (continuous.intervalIntegrable _ _) ileft left_point
  have ub := intervalIntegral.integral_mono_on (μ := volume) (show R ≤ R+h by linarith)
    iright (continuous.intervalIntegrable _ _) right_point
  rw [← left, square_integral] at lb
  rw [← right, square_integral] at ub
  have leftForm :
      c*((R^3-(R-h)^3)/3) = A R*(h*(1-h/R+h^2/(3*R^2))) := by
    dsimp [c]; field_simp; ring
  have rightForm :
      c*(((R+h)^3-R^3)/3) = A R*(h*(1+h/R+h^2/(3*R^2))) := by
    dsimp [c]; field_simp; ring
  rw [leftForm] at lb
  rw [rightForm] at ub
  have lower : 0 ≤ 1 - h/R := sub_nonneg.mpr ((div_le_one hr).mpr hR)
  have correction : 0 < h^2/(3*R^2) := div_pos (sq_pos_of_pos hpos) (by positivity)
  exact ⟨(div_le_iff₀ (mul_pos hpos (by positivity))).2 ub,
    (le_div_iff₀ (mul_pos hpos (add_pos_of_nonneg_of_pos lower correction))).2 lb⟩

end OPH.FocusedShell
