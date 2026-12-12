import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

namespace SkyAngles

/-- g = cosh d, z is the squared fraction of static radius. The signs
correspond to parallel forward axes at opposite optical displacements.
The last hypothesis is the squared transverse projection. -/
theorem invert {a m b g v z : ℝ}
    (oblique : m ≠ 0) (separated : a ≠ b)
    (left : a = g*m + v) (right : b = g*m - v)
    (project : v^2*z = (g^2-1)*(3+m^2)) :
    g = (a+b)/(2*m) ∧ z = 4*(g^2-1)*(3+m^2)/(a-b)^2 := by
  constructor
  · apply (eq_div_iff (mul_ne_zero (by norm_num) oblique)).mpr
    rw [left, right]
    ring
  · apply (eq_div_iff (pow_ne_zero _ (sub_ne_zero.mpr separated))).mpr
    rw [left, right]
    calc
      _ = 4*(v^2*z) := by ring
      _ = _ := by rw [project]; ring

/-- The inference on a round shell of independently measured area S. -/
theorem area {S B z curvature K : ℝ}
    (survey : S = z*B) (geometry : B*curvature = K) :
    S*curvature = z*K := by
  rw [survey, mul_assoc, geometry]

/-- With two ports in the ratio x, the bearings give g = 1/x and
v = 1+1/x, up to reversal. -/
theorem mixture {x z : ℝ} (positive : 0 < x)
    (proj : (1+1/x)^2*z = ((1/x)^2-1)*(3+1^2)) :
    z*(1+x) = 4*(1-x) := by
  field_simp at proj
  apply mul_left_cancel₀ (show 1+x ≠ 0 by linarith)
  linarith

theorem ideal_iff {x z : ℝ} (relation : z*(1+x) = 4*(1-x)) :
    z = 1 ↔ 5*x = 3 := by
  constructor
  · intro hz; rw [hz] at relation; linarith
  · intro hx
    have h : x = 3/5 := by linarith
    rw [h] at relation
    linarith

/-- In a triangle with angles 120°, b, b, the angular cosine law
reduces to 3 G = √3 cot b along either equal leg. The recorded
moments give √3 cot b = 14/6. No real distance has this cosh. -/
theorem impossible {G : ℝ} (curvature : 1 ≤ G)
    (angles : 3*G = 14/6) : False := by
  linarith

assert_no_sorry invert
assert_no_sorry area
assert_no_sorry mixture
assert_no_sorry ideal_iff
assert_no_sorry impossible
end SkyAngles
