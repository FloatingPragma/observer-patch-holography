import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The input symbols are normalized by the endpoint separation and one
neutral action.  The measured odd read selects the root above one half. -/

namespace ReciprocalSeam.ChargeRadius

theorem mixed {δ ω x z : ℝ} (line : ω^2 = 1+δ^2)
    (width : x*ω^2 = 1) (address : z = δ*x) :
    z^2 = x*(1-x) := by
  rw [address]
  rw [line] at width
  nlinarith only [congrArg (fun r : ℝ => x*r) width]

theorem identifiable {x y : ℝ} (hx : 1/2 < x) (hy : 1/2 < y)
    (same : x*(1-x) = y*(1-y)) : x = y := by
  have h : (x-y)*(x+y-1) = 0 := by nlinarith only [same]
  rcases mul_eq_zero.mp h with h | h <;> linarith

theorem between_lines {x z w : ℝ} (h : z^2 = x*(1-x))
    (total : w = 1-z^2) : w-x = (1-x)^2 := by
  rw [total,h]
  ring

theorem onset {x ω R v : ℝ} (hω : 0 < ω) (hr : 0 < R)
    (width : x*ω^2 = 1) (profile : x = 4*R^2) (speed : 2*v = 1) :
    R*ω = v := by
  rw [profile] at width
  have h : (2*(R*ω)-1)*(2*(R*ω)+1) = 0 := by nlinarith only [width]
  rcases mul_eq_zero.mp h with h | h
  · linarith
  · linarith [mul_pos hr hω]

theorem half {s ω R v : ℝ} (hr : 0 < R) (hv : R*ω = v) :
    R*s < v ↔ s < ω := by
  rw [← hv, mul_lt_mul_iff_right₀ hr]

assert_no_sorry mixed
assert_no_sorry identifiable
assert_no_sorry between_lines
assert_no_sorry onset
assert_no_sorry half
end ReciprocalSeam.ChargeRadius
