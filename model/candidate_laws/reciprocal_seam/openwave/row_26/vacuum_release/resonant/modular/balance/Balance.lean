import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Consequences of the finite filter compression and the measured orientations. -/
namespace OPH.ReciprocalSeam.RimBalance
open Real
noncomputable section

/-- The retained port has exponential amplitude with exponent -t (2+e).
Square the amplitude, divide by the common weight, and compare any two
levels. Offsets and the retained fraction drop out of the ledger. -/
def retained (t z e : ℝ) := (exp (-t * (2+e)))^2 / z

theorem quiet_slope (t z e f : ℝ) (hz : 0 < z) :
    -log (retained t z f) + log (retained t z e) = 2*t*(f-e) := by
  unfold retained
  rw [log_div (pow_ne_zero 2 (exp_ne_zero _)) hz.ne',
    log_div (pow_ne_zero 2 (exp_ne_zero _)) hz.ne', log_pow, log_pow, log_exp, log_exp]
  push_cast
  ring

/-- The unknown sum of populations need not equal one on a single line. -/
theorem energy (p w g : ℝ) :
    (-g/2)*((p+w)/2) + (g/2)*((p-w)/2) = -g*w/2 := by ring

/-- Per angular multiplicity the two gap totals from a sharp or single-pair
launch are equal. In thermal equilibrium these weights would be proportional
to cosh(beta * halfGap). Two different positive splittings force beta zero. -/
theorem flat_totals (a b beta : ℝ) (ha : 0 ≤ a) (hab : a < b)
    (same : cosh (beta*a) = cosh (beta*b)) : beta = 0 := by
  by_contra h
  have lt : cosh (beta*a) < cosh (beta*b) := by
    rw [cosh_lt_cosh, abs_mul, abs_mul, abs_of_nonneg ha,
      abs_of_nonneg (ha.trans hab.le)]
    exact mul_lt_mul_of_pos_left hab (abs_pos.mpr h)
  exact lt.ne same

/-- Error budget for one low-angle corrector between contractions.
Here m is the number of passes, h the per-contact strength. -/
theorem quiet_budget (m h t : ℝ) (time : m*h = t) :
    m * (h * (5 / 100000) + h^2 * (29/2 + 8 * 1800)) + 2*(1800*h) =
      t * (5/100000) + h * (1800*(2 + 8*t) + (29/2)*t) := by
  rw [← time]
  ring

assert_no_sorry quiet_slope
assert_no_sorry energy
assert_no_sorry flat_totals
assert_no_sorry quiet_budget

end
end OPH.ReciprocalSeam.RimBalance
