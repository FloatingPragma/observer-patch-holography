import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! A remote pilot aperture and the necessary secant test for nested surveys.
A correspondence to proper measurements is an independent premise. -/
namespace ReciprocalSeam.SignalCoarea
set_option autoImplicit false

/-- Two non-collinear calibrated writes force the normal to their plane.
The second has a nonzero first coordinate. -/
theorem only_normal (a b c f g : ℝ) (hf : f ≠ 0)
    (first : b-c = 0) (second : a*f+b*g+c*(f-g) = 0) :
    b = -a ∧ c = -a := by
  have h : (a+c)*f = 0 := by
    rw [sub_eq_zero.mp first] at second
    linarith
  have he := (mul_eq_zero.mp h).resolve_right hf
  constructor <;> linarith

/-- Equal volume requires a nonzero change in the height noise. -/
theorem footprint (s r d : ℝ) (hs : 0 < s) (hu : s < 81/10)
    (hr : 1/4 < r) (hd : 4*s*d = -(1/6 + 3*r/2)) :
    d < -1/60 := by
  nlinarith

/-- With a common apex, cone volume is affine in footprint area even
if an unknown interior volume is added. -/
theorem two_secants (a b c h k : ℝ) :
    ((h*c+k)-(h*b+k))*(b-a) = ((h*b+k)-(h*a+k))*(c-b) := by ring

/-- An affine intercept cancels in the geometric test. -/
theorem spatial_secant (x y : ℝ) (ha : x + y ≠ 0) (hb : y - x ≠ 0) :
    (y^3-x^3)/(y^2-x^2) = (x^2+x*y+y^2)/(x+y) := by
  have h : y^2 - x^2 ≠ 0 := by
    rw [show y^2 - x^2 = (x+y)*(y-x) by ring]
    exact mul_ne_zero ha hb
  field_simp
  ring

theorem gap (x y j k : ℝ) (xl : 1018/1000 < x) (xu : x < 1019/1000)
    (yl : 1723/1000 < y) (hj : (1+x)*j = 1+x+x^2)
    (hk : (x+y)*k = x^2 + x*y + y^2) :
    138/100*j < k := by
  have a : j < 1515/1000 := by
    nlinarith [mul_pos (show 0 < 1019/1000 - x by linarith)
      (show 0 < 1019/1000+x-515/1000 by linarith)]
  have b : 2101/1000 < k := by
    nlinarith [sq_nonneg (x-1018/1000), sq_nonneg (y-1723/1000),
      mul_pos (show 0 < x-1018/1000 by linarith) (show 0 < y-1723/1000 by linarith)]
  linarith

/-- A common proportional correction smaller than 15% cannot reconcile
two such secants with one positive constant. -/
theorem tolerance (j k h : ℝ) (hj : 0 < j) (hk : 138/100*j < k)
    (lower : 85/100*k ≤ h) (upper : h ≤ 115/100*j) : False := by linarith

/-- A shared volume offset or a contribution proportional to area cannot
cancel the curvature discrepancy from a common fractional area loss. -/
theorem non_affine (a b c k u v : ℝ) (ha : 0 < a) (hb : a < b) (hc : b < c)
    (hk : k ≠ 0) :
    let F := fun r : ℝ => u + v*r^2 + k*r^3
    (F c - F b)*(b^2-a^2) ≠ (F b - F a)*(c^2-b^2) := by
  dsimp
  apply sub_ne_zero.mp
  have h₁ : 0 < b := lt_trans ha hb
  have h₂ : 0 < c := lt_trans h₁ hc
  have h₃ := mul_ne_zero hk (mul_ne_zero (ne_of_gt (sub_pos.mpr hb))
    (mul_ne_zero (ne_of_gt (sub_pos.mpr hc))
      (mul_ne_zero (ne_of_gt (sub_pos.mpr (lt_trans hb hc)))
        (ne_of_gt (add_pos (add_pos (mul_pos ha h₁) (mul_pos h₁ h₂)) (mul_pos ha h₂))))))
  convert h₃ using 1
  ring

assert_no_sorry non_affine
assert_no_sorry only_normal
assert_no_sorry footprint
assert_no_sorry two_secants
assert_no_sorry spatial_secant
assert_no_sorry gap
assert_no_sorry tolerance
end ReciprocalSeam.SignalCoarea
