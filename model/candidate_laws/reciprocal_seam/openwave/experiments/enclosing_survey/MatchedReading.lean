import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Area-preserving changes with a common input bank. The two always-open
groups see the same conditional vacancy rate. A signed reader may keep
the vacancy flag in either group or both.
-/
namespace MatchedReading

open Real

/-- The accepted small mask requires the vacancy. The same weight of
vacancies also appears in each of the two large masks. -/
theorem fixed_offer (x r y z : ℝ) (law : x*(2+r) = r)
    (openMass : 2*y = 1-x) (vacancy : z = y*r) :
    z = x ∧ y-z = (1-3*x)/2 := by
  have h : z = x := by
    have hy : 2*y*r = (1-x)*r := congrArg (fun a => a*r) openMass
    nlinarith
  exact ⟨h, by linarith⟩

/-- Given the same signed frequencies in both surveys, a flag inside
an open mask has pilot probabilities 1/15 and 6/15. Its nonzero
modular derivative cannot be canceled by a second equal flag. -/
theorem flag_response (q : ℝ) :
    -(q*log (1/15) + (-q)*log (6/15)) = q*log 6 := by
  rw [show (6:ℝ)/15 = 6*(1/15) by norm_num, log_mul (by norm_num) (by norm_num)]
  ring

theorem matched_selects (q a b : ℝ) (move : 0 < q)
    (l : 0 ≤ a) (r : 0 ≤ b)
    (invariant : (a+b)*(q*log 6) = 0) : a = 0 ∧ b = 0 := by
  have h := mul_pos move (log_pos (show (1:ℝ) < 6 by norm_num))
  have z := (mul_eq_zero.mp invariant).resolve_right h.ne'
  constructor <;> linarith

/-- The four fixed-offer response slopes. a and b are either zero or
one. With both flags the coefficient is 3 log 6 per unit dx. -/
theorem fixed_slope (a b : ℝ) :
    -(log (1/15) + (2-a-b)*(-1/2)*log (7/15) +
      (a+b)*(log (1/15) - (3/2)*log (6/15))) =
     log 7 + (a+b)/2*(3*log 6-log 7) := by
  rw [show (6:ℝ)/15 = 6*(1/15) by norm_num, log_mul (by norm_num) (by norm_num),
      show (7:ℝ)/15 = 7*(1/15) by norm_num, log_mul (by norm_num) (by norm_num)]
  ring

assert_no_sorry fixed_offer
assert_no_sorry flag_response
assert_no_sorry matched_selects
assert_no_sorry fixed_slope
end MatchedReading
