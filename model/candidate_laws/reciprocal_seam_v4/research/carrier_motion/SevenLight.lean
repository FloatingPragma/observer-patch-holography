import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SevenLight

/-- Each nonzero determinant series starts, after removing its monomial
    and leading coefficient, with 1+a z+b z². Logarithmic coefficients
    through the second order add under convolution. -/
theorem convolution (a b c d : ℝ) :
    (b+d+a*c) - (a+c)^2/2 = (b-a^2/2)+(d-c^2/2) := by ring

/-- Any stationary sender and receiver series cancel separately. -/
theorem localFilters (x y u v i j k l : ℝ) :
    (i+x+l)+(j+y+k)-(i+u+k)-(j+v+l)=x+y-u-v := by ring

/-- No common factor times two positive lengths has these signs. -/
theorem signs (g u v : ℝ) (hu : 0 < u) (hv : 0 < v)
    (xa : g*u = -2/27) (ab : g*v = 4/27) : False := by
  rcases le_total 0 g with h|h
  · linarith [mul_nonneg h hu.le]
  · linarith [mul_nonpos_of_nonpos_of_nonneg h hv.le]

/-- Noncollinearity excludes even an intercept shared over all pairs. -/
theorem affine (s t m n u v w : ℝ) :
    ((s+m*u)-(s+m*v))*((t+n*w)-(t+n*v)) -
    ((s+m*w)-(s+m*v))*((t+n*u)-(t+n*v)) = 0 := by ring

theorem obstruction :
    ((-1/3:ℝ)-(-11/18))*((-133/144)-(-199/216)) -
    ((-11/18)-(-11/18))*((-3133/5832)-(-199/216)) = -5/7776 := by
  ring

theorem slopes (g u v : ℝ) (xa : g*u = -1/3)
    (ab : g*v = -11/18) : 11*u=6*v := by
  have h : g ≠ 0 := by intro h; rw [h, zero_mul] at xa; linarith
  apply mul_left_cancel₀ h
  linarith

/-- Return bins admit arbitrary endpoints and continuous hidden dates.
    With self readings, the distant-to-middle ratio must exceed three. -/
theorem windows (xy yx xx yy bd db bb dd : ℝ)
    (a : 4 < xy) (b : 4 < yx) (c : xx ≤ 1) (d : yy ≤ 1)
    (e : bd ≤ 1) (f : db ≤ 1) (g : 0 < bb) (h : 0 < dd) :
    3*(bd+db-bb-dd) < xy+yx-xx-yy := by linarith

theorem offset (q u v a b : ℝ) :
    (q+u+b)+(q+v+a)-(u+a)-(v+b)=2*q := by ring

assert_no_sorry windows
assert_no_sorry offset
assert_no_sorry convolution
assert_no_sorry localFilters
assert_no_sorry signs
assert_no_sorry affine
assert_no_sorry obstruction
assert_no_sorry slopes

end ReciprocalSeamV4.SevenLight
