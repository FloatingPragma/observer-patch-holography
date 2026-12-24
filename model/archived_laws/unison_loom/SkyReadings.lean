import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for SKY.md. The differential equations, the
calibration and the acceleration remainder are hypotheses of the reading. -/
namespace Loom.SkyReadings

-- A null plane profile solves the flat equation. Here b is its
-- second derivative and the spatial derivatives pick up n_i squared.
theorem null_profile (x y z b : ℝ) (unit : x^2+y^2+z^2=1) :
    b-(x^2*b+y^2*b+z^2*b)=0 := by
  rw [← add_mul, ← add_mul, unit]
  ring

-- Multiply the conformally coupled equation for m U by m.
theorem conformal (m u dm dd lap : ℝ) (flat : dd = lap) :
    m*(2*dm+m*dd-m*lap)-2*(u+m*dm)+2*u=0 := by
  rw [flat]
  ring

-- An unknown positive detector gain can absorb that multiplication.
theorem gain (m g u : ℝ) (hm : 0 < m) :
    (g/m)*(m*u)=g*u := by
  field_simp

-- In a radial optical chart a static release at rest has outward
-- coordinate acceleration -A'/A. Multiply A by a factor h.
theorem pull (A d h b : ℝ) (ha : 0 < A) (hh : 0 < h) :
    -(h*d+b*A)/(h*A) = -d/A-b/h := by
  field_simp
  ring

-- At the measured location the gain can be exactly one and its
-- derivative still changes the predicted acceleration by any amount.
theorem prescribed (A d extra : ℝ) (ha : 0 < A) :
    -(1*d+extra*A)/(1*A) = -d/A-extra := by
  simpa using pull A d 1 extra ha zero_lt_one

-- Take observed minus reference radar radii at three common times.
-- b bounds second-difference truncation in the numerator.
theorem inward (xm x0 xp ym y0 yp b e dt2 a : ℝ)
    (time : 0 < dt2)
    (remainder : a*dt2 ≤ xm-2*x0+xp+b)
    (left : xm-ym ≤ e) (centre : y0-x0 ≤ e) (right : xp-yp ≤ e)
    (signal : ym-2*y0+yp+b+4*e < 0) : a < 0 := by
  by_contra! h
  linarith [mul_nonneg h time.le]

assert_no_sorry null_profile
assert_no_sorry conformal
assert_no_sorry gain
assert_no_sorry pull
assert_no_sorry prescribed
assert_no_sorry inward

end Loom.SkyReadings
