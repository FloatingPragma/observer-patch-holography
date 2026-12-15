import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A source trial keeps the areal boundary fixed. A second, radial
calibration moves it on the reference. Physical identification of the
shells, clocks, and the entropy register is separate. -/

namespace ReciprocalSeam.CapStationarity

/-- Subtract the response to a radial adjustment that cancels the
measured volume change. Here k and b are the reference area and entropy
derivatives per unit volume, alpha is the area gain. -/
theorem trim (alpha b k ds da dv : ℝ) :
    (ds - b*dv) + alpha*(da-k*dv) =
      ds + alpha*da - (b+alpha*k)*dv := by ring

/-- Moving the chosen rim adds a radial tangent and cannot affect this comparison. -/
theorem same_ball (alpha b k ds da dv w : ℝ) :
    ds+b*w + alpha*(da+k*w) - (b+alpha*k)*(dv+w) =
      ds + alpha*da - (b+alpha*k)*dv := by ring

/-- A positive slope on X forces a nonzero response and fixes the null
or equality test for Y on the same stop, without a sign assumption on gain. -/
theorem paired (gain s x y m : ℝ) (hs : s ≠ 0)
    (hx : s = gain*x) (hy : m*s = gain*y) :
    x ≠ 0 ∧ y = m*x := by
  have hg : gain ≠ 0 := by
    intro h
    apply hs
    rw [hx, h, zero_mul]
  constructor
  · intro h
    apply hs
    rw [hx, h, mul_zero]
  · apply mul_left_cancel₀ hg
    rw [← hy, hx]
    ring

/-- Two absolute residual tolerances bound a held comparison.
The application uses the same gain at a given stop. -/
theorem held (gain s x y e : ℝ)
    (xlo : -e ≤ s - gain*x) (xhi : s - gain*x ≤ e)
    (ylo : -e ≤ s - gain*y) (yhi : s - gain*y ≤ e) :
    -(2*e) ≤ gain*(x-y) ∧ gain*(x-y) ≤ 2*e := by
  constructor <;> linarith

/-- In a two-profile control, one setting has a null vector. -/
theorem one_return (a b v w : ℝ) :
    a*(-b)+b*a = 0 ∧ v*(-b)+w*a = a*w-b*v := by
  constructor <;> ring

/-- A second independent central return also identifies the volume
functional in this class. The nonzero determinant is checked separately. -/
theorem two_returns (a b c d v w x y : ℝ) :
    (a*d-b*c)*(v*x+w*y) =
      (v*d-w*c)*(a*x+b*y) + (w*a-v*b)*(c*x+d*y) := by ring

assert_no_sorry trim
assert_no_sorry same_ball
assert_no_sorry paired
assert_no_sorry held
assert_no_sorry one_return
assert_no_sorry two_returns

end ReciprocalSeam.CapStationarity
