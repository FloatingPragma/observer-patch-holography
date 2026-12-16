import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra for a receiving face. A surface scalar clock and a
physical identification of the unresolved alternatives are hypotheses. -/

namespace ReciprocalSeam.SurfaceBalance
open Real
noncomputable section

theorem directions (x y z : ℝ) :
    (x + z) * (y + z) - (-z)^2 = x*y+y*z+z*x := by ring

/-- For a zero-shift metric and a calibrated clock the area density is
fixed. The common conversion from magnetic units cancels. -/
theorem area (a b c area N : ℝ) (ha : area ≠ 0)
    (metric : a*c-b^2 = area^2) :
    (c*N^2/area^2 * (a*N^2/area^2) - (-b*N^2/area^2)^2)*area^2 = N^4 := by
  field_simp
  rw [← metric]
  ring

theorem gain (r a b : ℝ) (hr : r ≠ 0) : (r*a)*(b/r) = a*b := by
  field_simp

/-- A constant optical determinant forces twice the fractional clock
change in the area, wherever the determinant formula holds. -/
theorem clock_area (A N d u v : ℝ) (pos : A ≠ 0) (hn : N ≠ 0)
    (scale : d*A^2 = N^4) (rate : 2*d*A*u = 4*N^3*v) :
    u/A = 2*v/N := by
  have h : 2*N^4*u = 4*N^3*v*A := by
    rw [← scale]
    linear_combination A * rate
  field_simp
  apply mul_left_cancel₀ (show (2:ℝ)*N^3 ≠ 0 by positivity)
  linarith only [h]

def H (x v t : ℝ) := -(x+t*v) * log (x+t*v)
private theorem slope (x v : ℝ) (hx : 0 < x) :
    HasDerivAt (H x v) (-v * (log x + 1)) 0 := by
  have h : HasDerivAt (fun t : ℝ => x+t*v) v 0 := by
    simpa using (((hasDerivAt_id' (0 : ℝ)).mul_const v).const_add x)
  have k := h.neg.mul (h.log (by simpa using hx.ne'))
  simp only [Pi.neg_apply, zero_mul, add_zero] at k
  convert k using 1
  field_simp
  ring

def shared (u v t : ℝ) :=
  H (1/4) u t + H (1/2) (-(u+v)) t + H (1/4) v t

/-- Both independent variations of the signed, shared reading. -/
theorem first_law (u v : ℝ) :
    HasDerivAt (shared u v) (log 2 * (u+v)) 0 := by
  have h := ((slope (1/4) u (by norm_num)).add
    (slope (1/2) (-(u+v)) (by norm_num))).add (slope (1/4) v (by norm_num))
  have r : log (1/4) = log (1/2) - log 2 := by
    rw [← log_div (by norm_num) (by norm_num)]
    norm_num
  convert h using 1
  rw [r]
  ring

/-- Only the zero sector leaves two unresolved equiprobable alternatives. -/
theorem stationary (u v : ℝ) :
    HasDerivAt (fun t => shared u v t + (1/2 - t*(u+v))*log 2) 0 0 := by
  have d := (((hasDerivAt_id' (0 : ℝ)).mul_const (u+v)).const_sub (1/2)).mul_const (log 2)
  convert (first_law u v).add d using 1
  ring

/-- Unique quadratic calibration after using both signs. -/
theorem calibration (a b : ℝ)
    (minus : a * (1948^2 - 1949^2) + b * (1948 - 1949) = log 2)
    (plus : a * (1950^2 - 1949^2) + b * (1950 - 1949) = log 2) :
    a = log 2 ∧ b = -3898 * log 2 := by
  constructor <;> linarith only [minus,plus]

/-- A surface of unchanged area cannot cancel a positive entropy variation. -/
theorem surface_test (u v η : ℝ) (h : 0 < u + v) :
    0 < log 2 * (u+v) + η * 0 := by
  rw [mul_zero, add_zero]
  exact mul_pos (log_pos (by norm_num)) h

assert_no_sorry directions
assert_no_sorry area
assert_no_sorry gain
assert_no_sorry clock_area
assert_no_sorry first_law
assert_no_sorry stationary
assert_no_sorry calibration
assert_no_sorry surface_test
end
end ReciprocalSeam.SurfaceBalance
