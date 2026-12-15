import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! What two endpoint means fix, once the response trace and the
    linear derivative weights have been established on this pilot. -/

namespace ReciprocalSeam.AngularMeter

noncomputable section

/-- Real part of the measured Hermitian comparison, in the extreme modes. -/
def pair (x y b c f : ℝ) : ℝ :=
  (-x) * (b*x + c*y) + y * (c*x + f*y)

theorem signed (x y b c f : ℝ) :
    pair x y b c f = y^2 * f - x^2 * b := by
  unfold pair
  ring

/-- Endpoints at ±1/6 about the reference. The real off-diagonal
    element c is unrestricted. The common initial level cancels. -/
theorem recover (l m u x y b c d f base left right tr : ℝ)
    (hx : (u-l)*x^2 = m-l) (hy : (u-l)*y^2 = u-m)
    (ht : b + d + f = tr)
    (hl : left = base - pair x y b c f / 6)
    (hr : right = base + pair x y b c f / 6) :
    (u-l)*3*(right-left) + m*tr = l*b + m*d + u*f := by
  rw [hr, hl, signed, ← ht]
  linear_combination f * hy - b * hx

/-- A constant entropy derivative cannot match both area slopes when
    the leading small-ball coefficient dominates the remainder difference. -/
theorem two_sizes (s η q small large : ℝ)
    (he : 0 < η) (gap : large - small < 15*q)
    (first : s + η * (-q + small) = 0)
    (second : s + η * (-16*q + large) = 0) : False := by
  linarith [mul_lt_mul_of_pos_left gap he]

assert_no_sorry recover
assert_no_sorry two_sizes

end
end ReciprocalSeam.AngularMeter
