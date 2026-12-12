import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace LapObserver

/-- x is inverse squared proper duration, p is squared circumference.
    The geometric derivation supplies the measured rotation w. -/
theorem line {x p g q w a b : ℝ} (clock : g^2 = 1+p*x)
    (spin : w*q = g) (intercept : a*q^2 = 1) (slope : b = a*p) :
    w^2 = a+b*x := by
  calc
    _ = (w*q)^2*a := by
      rw [mul_pow]
      linear_combination -w^2 * intercept
    _ = a+b*x := by rw [spin, clock, slope]; ring

/-- Two distinct periods give unique intercept and slope. -/
theorem unique {a b c d x y : ℝ} (sep : x ≠ y)
    (f : a + b*x = c + d*x) (s : a + b*y = c + d*y) :
    a = c ∧ b = d := by
  have h : (b-d)*(x-y) = 0 := by linear_combination f-s
  have e := sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr sep))
  subst d
  exact ⟨by linarith,rfl⟩

/-- k is Λ/(12π²) with durations expressed as light distances. -/
theorem curvature {p k q a b : ℝ} (eq : q^2 + k*p = 1)
    (intercept : a*q^2 = 1) (slope : b = a*p) : b*k = a-1 := by
  rw [slope]
  linear_combination a*eq - intercept

/-- Given any bound m on the first whole turns, waiting n times as long
    with n² > 4m²/3 bounds the drop from n to 2n by less than one. -/
theorem separation {a b m n y : ℝ} (hb : 0 < b)
    (initial : a + b ≤ m^2) (ha : 0 < a)
    (past : 4*m^2 < 3*n^2) (lap : y*n^2 = b) :
    0 < y ∧ 3*y < 4 := by
  constructor
  · by_contra! neg
    nlinarith [mul_nonpos_of_nonpos_of_nonneg neg (sq_nonneg n)]
  · by_contra! bad
    nlinarith [mul_le_mul_of_nonneg_right bad (sq_nonneg n)]

assert_no_sorry line
assert_no_sorry unique
assert_no_sorry curvature
assert_no_sorry separation
end LapObserver
