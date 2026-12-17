import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.TransitLimits

/-- At three receiving holders, stationary lags and arbitrary sender scales drop out. -/
theorem straight (d e u v a b c : ℝ) :
    2*((5*d+u+a)-(8*e+v+a)) - 3*((4*d+u+b)-(7*e+v+b)) +
    ((2*d+u+c)-(5*e+v+c)) = 0 := by ring

/-- A second unmarked comparison rejects equal middle links for sender scales. -/
theorem path (a d u v b c e : ℝ) (hd : 0 < d) :
    ((2*a+u+b)-(4*d+v+b)) - 2*((4*a+u+c)-(2*d+v+c)) +
    ((6*a+u+e)-(3*d+v+e)) < 0 := by linarith

theorem equal_links (x y z : ℝ) :
    (x-2*y) - 2*((x+y)-y) + ((x+2*y+z)-z) = 0 := by ring

/-- Either axis may carry the rates on a constant tableau. -/
theorem rectangle (s t a d x y z : ℝ) (hy : 0 < y)
    (ba : s+a=x) (bd : s+d=y+z) (ca : t+a=x+y) (cd : t+d=z) : False := by
  linarith

/-- The same four readings bound the middle link with a uniform error. -/
theorem uncertainty (s t a d x y z eps : ℝ)
    (ba : s+a ≤ x+eps) (bd : y+z ≤ s+d+eps)
    (ca : x+y ≤ t+a+eps) (cd : t+d ≤ z+eps) : y ≤ 2*eps := by
  linarith

assert_no_sorry straight
assert_no_sorry path
assert_no_sorry equal_links
assert_no_sorry rectangle
assert_no_sorry uncertainty

end ReciprocalSeamV4.TransitLimits
