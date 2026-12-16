import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar identities used for the finite-field comparison. Inputs to the
first two lemmas are the two residual skew equations in singular coordinates.
The last two lemmas are for a static inventory with one lower and three
positive charges. No equality between field and contact prices is assumed. -/

namespace ReciprocalSeam.QQuadratic

theorem distinct {s t x y : ℝ} (hne : s ^ 2 ≠ t ^ 2)
    (h : t * x + s * y = 0) (k : s * x + t * y = 0) :
    x = 0 ∧ y = 0 := by
  have a : (s ^ 2 - t ^ 2) * x = 0 := by linear_combination s * k - t * h
  have b : (s ^ 2 - t ^ 2) * y = 0 := by linear_combination s * h - t * k
  exact ⟨(mul_eq_zero.mp a).resolve_left (sub_ne_zero.mpr hne),
    (mul_eq_zero.mp b).resolve_left (sub_ne_zero.mpr hne)⟩

theorem repeated {s x y : ℝ} (hs : s ≠ 0) (h : s * x + s * y = 0) :
    x + y = 0 := by
  rw [← mul_add] at h
  exact (mul_eq_zero.mp h).resolve_left hs

def price (a b c pairSum : ℝ) := 3 * (a + b + c) - pairSum

theorem contrast (a b c d e f pairSum : ℝ) :
    (price d e f pairSum - price a b c pairSum) / 2 =
      3 / 2 * ((d - a) + (e - b) + (f - c)) := by
  unfold price
  ring

theorem fourTriples {a b c d : ℝ}
    (h : a+b+c = 0) (i : a+b+d = 0) (j : a+c+d = 0) (k : b+c+d = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

assert_no_sorry distinct
assert_no_sorry repeated
assert_no_sorry contrast
assert_no_sorry fourTriples

end ReciprocalSeam.QQuadratic
