import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.QuietCurrent

/-- On panel 278 the six measured increments give 2z = 5x.
Both variables here use the double end's sign. -/
theorem range_of_six {x z : ℝ} (measured : 2*z = 5*x)
    (lo : 0 ≤ z) (hi : z ≤ 3) : 0 ≤ x ∧ x ≤ 6/5 := by
  constructor <;> linarith

/-- A finite error bound for excluding equal halves without assuming integrality. -/
theorem exclude_half {x z err : ℝ} (measured : 5*x - 2*z ≤ err)
    (hi : z ≤ 3) (small : err < 3/2) : x < 3/2 := by
  linarith

/-- The additional seam and a quiet seam determine x, including at zero. -/
theorem with_peer {x a b : ℝ} (law : x = 9*(a+b))
    (ha : a = -1/15) (hb : b = 1/15) : x = 0 := by
  linarith

/-- Arithmetic of the passive two-contact ambiguity. -/
theorem halves_hidden {a b : ℝ} (sum : a+b = -3) :
    ((-3/2 : ℝ) - a) + ((-3/2 : ℝ) - b) = 0 := by
  linarith

/-- If one common complementary pair applies, one recovered endpoint
determines both charges on every copy. No bound on signs is needed. -/
theorem common_pair {d u v r : ℝ} (balance : u + v = d)
    (origin : r = u ∨ r = v) (endpoint : r = 0 ∨ r = d) :
    (u = 0 ∧ v = d) ∨ (u = d ∧ v = 0) := by
  rcases origin with h | h <;> rcases endpoint with k | k
  · left; constructor <;> linarith
  · right; constructor <;> linarith
  · right; constructor <;> linarith
  · left; constructor <;> linarith

assert_no_sorry range_of_six
assert_no_sorry exclude_half
assert_no_sorry with_peer
assert_no_sorry halves_hidden
assert_no_sorry common_pair
end ReciprocalSeam.QuietCurrent
