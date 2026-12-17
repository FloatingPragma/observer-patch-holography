import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three consecutive local readings. Analytic interpolation, physical
calibration and interpretation of the chord rule are separate premises. -/
namespace ReciprocalSeamV4.JointTime

/-- Secants of the optical lapse through three marks. -/
theorem deviation (u v a b c : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (u+v)*(b - (v*a+u*c)/(u+v)) =
      u*v*((b-c)/v - (a-b)/u) := by
  have h : 0 < u+v := by linarith
  field_simp
  ring

/-- At any earlier interpolation point the nonnegative defect from the
end chord times v is bounded by the measured defect times total length.
Swap u and v for the other side. -/
theorem tube (u v x d e : ℝ) (hv : 0 < v)
    (hx : 0 ≤ x) (he : 0 ≤ e)
    (h : v*d ≤ (u+v-x)*e) :
    d ≤ (u+v)*e/v := by
  apply (le_div_iff₀ hv).mpr
  nlinarith only [h, mul_nonneg hx he]

theorem slope (a u v H : ℝ) :
    a-H*(u+v) = a-H*u-H*v := by ring

/-- Square of the constant-curvature proper-time addition formula. -/
theorem chord (a b c K : ℝ) :
    (c^2-a^2-b^2-K*a^2*b^2/2)^2 -
     4*a^2*b^2*(1+K*a^2/4)*(1+K*b^2/4) =
    (c-a-b)*(c+a+b)*(c-a+b)*(c+a-b)-K*(a*b*c)^2 := by ring

theorem sign (a b c K : ℝ) (ha : 0<a) (hb : 0<b) (h : a+b<c)
    (hK : (c-a-b)*(c+a+b)*(c-a+b)*(c+a-b)=K*(a*b*c)^2) :
    0 < K := by
  have p : 0 < (c-a-b)*(c+a+b)*(c-a+b)*(c+a-b) :=
    mul_pos (mul_pos (mul_pos (by linarith) (by linarith)) (by linarith)) (by linarith)
  rw [hK] at p
  exact pos_of_mul_pos_left p (sq_nonneg _)

/-- Three optical positions whose successive intervals are u,v.
The same decreasing lapse gives an additive log scale. -/
theorem rates (a b c : ℝ) (hb : b ≠ 0) : (a/b)*(b/c) = a/c := by
  by_cases hc : c = 0
  · simp [hc]
  · field_simp

/-- The two crossed weight functions on one fixed interval. -/
theorem ratio (x z R f : ℝ) (h : z*(1-x) = R*x*(1-z)) :
    (1-x)*(z*f) = R*(x*((1-z)*f)) := by
  calc
    _ = (z*(1-x))*f := by ring
    _ = _ := by rw [h]; ring

/-- Changing the gain at every station can hide a change of lapse. -/
theorem gain (p q a b : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    (p/a)*(q/b)*(a*b)=p*q := by field_simp

/-- A sufficient three-mark inequality on measured stretch ratios.
The two positive lags need only be bounded relative to one another. -/
theorem logSlope (r s u v : ℝ) (hr : 1 < r) (hs : r^2 < s)
    (hu : 0 < u) (hv : 0 < v) (lag : v < 2*u) :
    Real.log r / u < Real.log s / v := by
  have h := Real.log_lt_log (pow_pos (by linarith : 0 < r) 2) hs
  rw [Real.log_pow] at h
  norm_num at h
  apply (div_lt_div_iff₀ hu hv).mpr
  nlinarith only [mul_lt_mul_of_pos_left lag (Real.log_pos hr),
    mul_lt_mul_of_pos_right h hu]

assert_no_sorry logSlope
assert_no_sorry deviation
assert_no_sorry tube
assert_no_sorry slope
assert_no_sorry chord
assert_no_sorry sign
assert_no_sorry rates
assert_no_sorry ratio
assert_no_sorry gain

end ReciprocalSeamV4.JointTime
