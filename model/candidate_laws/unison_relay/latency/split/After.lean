import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Conditional optical consequences of the interval support inequality.
No assumption about an electric signal is needed. Distance to the
stationary contact and the fraction of the clock's period consumed
by physical motion still need a calibration.
-/
namespace UnisonRelay.Latency.Split

theorem early (x l : ℝ)
    (upper : x + l ≤ 2)
    (measured : -15381/1000000000 ≤ -(2-x)/5 + 23*l/1000) :
    19999131/10000000 < x := by
  linarith

theorem optical (x l d M : ℝ)
    (rate : 1 ≤ M)
    (budget : x + l ≤ 2*M)
    (reach : x ≤ M*(2-d))
    (measured : x ≤ 2 → -15381/1000000000 ≤ -(2-x)/5 + 23*l/1000) :
    177*M*d/1000 ≤ 15381/1000000000 + 2*(M-1)/5 := by
  by_cases h : x ≤ 2
  · linarith [measured h]
  · linarith

theorem distance (d : ℝ)
    (reading : 177*(1:ℝ)*d/1000 ≤ 15381/1000000000 + 2*(1-1)/5) :
    d < 87/1000000 := by
  linarith

theorem minimum_rate (d M : ℝ)
    (rate : 1 ≤ M)
    (range : 1/3 ≤ d)
    (reading : 177*M*d/1000 ≤ 15381/1000000000 + 2*(M-1)/5) :
    1172975/1000000 < M := by
  have h := mul_le_mul_of_nonneg_left range (by linarith : 0 ≤ M)
  linarith

assert_no_sorry early
assert_no_sorry optical
assert_no_sorry distance
assert_no_sorry minimum_rate

end UnisonRelay.Latency.Split
