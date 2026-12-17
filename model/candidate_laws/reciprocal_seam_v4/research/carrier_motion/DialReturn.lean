import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Timed endpoint comparisons on seven markers. -/
namespace ReciprocalSeamV4.DialReturn

/-- A tie on the shorter equal arms forces the same remote cost.
The second tie cannot then be on strictly ordered arms. -/
theorem two_ties (u v x y c d a b : ℝ)
    (eq : x = y) (short : x+a+c = y+a+d)
    (long : u+b+c = v+b+d) : u = v := by linarith

/-- Sum five legs and subtract a sixth plus a two-leg return.
Clock origins cancel even if each endpoint has a different one. -/
theorem delay (r a b : ℕ → ℕ → ℝ) (f g : ℕ → ℝ)
    (leg : ∀ i j, r i j = a i j + f i + g j)
    (round : b 2 5 = r 2 5 + r 5 2)
    (positive : 0 ≤ f 3 + g 3 ∧ 0 ≤ f 4 + g 4)
    (arms : a 1 7 + a 2 5 + a 5 2 <
      a 1 2 + a 2 4 + a 3 7 + a 4 5 + a 5 3)
    (one : r 1 2 ≤ 1 ∧ r 2 4 ≤ 1 ∧ r 3 7 ≤ 1 ∧ r 4 5 ≤ 1 ∧ r 5 3 ≤ 1)
    (three : 2 < r 1 7) : b 2 5 < 3 := by
  linarith [leg 1 7, leg 2 5, leg 5 2, leg 1 2, leg 2 4,
    leg 3 7, leg 4 5, leg 5 3]

/-- A lower bound on common first-sample bin width from two sums. -/
theorem bins (x y s w : ℝ)
    (hx : 0 < x) (hy : 0 < y)
    (first : 2 + s*x ≤ 2*w)
    (second : 4 - s*y ≤ 2*w) :
    2*x + y ≤ w*(x+y) := by
  nlinarith [mul_le_mul_of_nonneg_right first hy.le,
    mul_le_mul_of_nonneg_right second hx.le]

/-- The same two inequalities, allowing an unknown reversal time.
The equal-arm convention gives k = d64. For unsnapped data take
k = d64 + d45 - d65. -/
theorem turnaround (x k s t : ℝ)
    (hx : 0 < x) (hk : x < k)
    (first : s*x < t) (second : 1+s*(x-k) < t) :
    x < k*t := by
  nlinarith [mul_lt_mul_of_pos_right first (sub_pos.mpr hk),
    mul_lt_mul_of_pos_right second hx]

assert_no_sorry turnaround
assert_no_sorry two_ties
assert_no_sorry delay
assert_no_sorry bins
end ReciprocalSeamV4.DialReturn
