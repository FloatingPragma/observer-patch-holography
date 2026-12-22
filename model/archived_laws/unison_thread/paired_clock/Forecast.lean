import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A proper loss for the measured equal mixture. The weights are
counts from the complete repairs. This proof does not infer those
counts from the repair law or assert natural sampling frequencies. -/

namespace Thread.LocalForecast

noncomputable def risk (x : ℝ) := (5 * (1-x)^2 + 59*x^2) / 64

noncomputable def informed (x y : ℝ) := (5 * ((1-x)^2 + 7*x^2) + 24*y^2) / 64

theorem local_square (x : ℝ) :
    risk x = 295/4096 + (x-5/64)^2 := by
  unfold risk
  ring

theorem informed_square (x y : ℝ) :
    informed x y = 280/4096 + (5/8)*(x-1/8)^2 + (3/8)*y^2 := by
  unfold informed
  ring

theorem cost_of_missing_report (x : ℝ) :
    15/4096 ≤ risk x - informed (1/8) 0 := by
  rw [local_square, informed_square]
  linarith [sq_nonneg (x-5/64)]

assert_no_sorry local_square
assert_no_sorry informed_square
assert_no_sorry cost_of_missing_report
#print axioms local_square
#print axioms informed_square
#print axioms cost_of_missing_report

end Thread.LocalForecast
