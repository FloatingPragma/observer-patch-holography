import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
The interval reader supplies the first two premises. Optical timing,
the proper clock, the lift and closure are independent hypotheses.
These implications do not assume an electric onset is a light signal.
-/
namespace UnisonRelay.Latency.Loop

theorem first_two (T q : ℝ)
    (enclosure : -444816 / 1000000000000 ≤ q)
    (support : q ≤ -(1 - T) / 20) :
    99999110368 / 100000000000 ≤ T := by
  linarith

theorem remaining (T t a b c : ℝ)
    (first : 99999110368 / 100000000000 ≤ T)
    (clock : T ≤ t)
    (path : a + b + c ≤ 1 - t) :
    a + b + c < 9 / 1000000 := by
  linarith

theorem radius (T total R A : ℝ)
    (first : 99999110368 / 100000000000 ≤ T)
    (duration : T ≤ total)
    (angle : 451084 / 1000000 ≤ A)
    (closed : total^2 + (R*A)^2 ≤ 1) :
    R < 9352 / 1000000 := by
  by_contra! h
  have ha := mul_le_mul h angle (by norm_num) (by linarith)
  have ht := mul_self_le_mul_self (by norm_num : (0:ℝ) ≤ 99999110368 / 100000000000)
    (first.trans duration)
  have hr := mul_self_le_mul_self (by norm_num :
    (0:ℝ) ≤ 9352 / 1000000 * (451084 / 1000000)) ha
  nlinarith

theorem relative_gap (m n : ℤ) (det : 3*m + 2*n = 0)
    (allowed : m - n = -6 ∨ m - n = 5 ∨ m - n = 6) :
    m = 2 ∧ n = -3 := by
  omega

assert_no_sorry first_two
assert_no_sorry remaining
assert_no_sorry radius
assert_no_sorry relative_gap

end UnisonRelay.Latency.Loop
