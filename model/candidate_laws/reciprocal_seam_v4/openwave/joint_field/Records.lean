import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.JointField

/-- All probabilities are unconditional, including the two losses.
    No independence between the exposures is required. -/
theorem retention (keep first both pass a b c : ℝ)
    (ha : keep ≤ 1/2 + a)
    (hb : 1/2 * (1/2 - b) ≤ first)
    (hc : 1/2 * first - c ≤ both)
    (outcome : pass ≤ keep - both) :
    pass ≤ 3/8 + a + b/4 + c := by
  linarith

/-- A common launch-independent unitary has row norms one.
    This form concerns one output and three equally weighted inputs. -/
theorem uniform (a b c : ℝ) (rowSum : a + b + c = 1) :
    a/3 + b/3 + c/3 = 1/3 := by
  linarith

/-- The two mixed electric moments solve an invertible system when
    the response factors have distinct squares. -/
theorem recover (a b x y p r : ℝ)
    (hp : p = b*x + a*y)
    (hr : r = a*(b^2-1)*x + b*(a^2-1)*y) :
    (a^2-b^2)*x = p*b*(a^2-1)-r*a := by
  rw [hp, hr]
  ring

/-- Excess of the conserved free quadratic from three coasting copies. -/
theorem coasting (d s t u m : ℝ)
    (coast : u = s + d^2*t - 2*d*m) :
    2*(s+t-d*m) = s+(2-d^2)*t+u := by
  rw [coast]
  ring

/-- Use the separately proved integrand bounds above and below the split. -/
theorem gain (bad r : ℝ)
    (tail : bad ≤ 3/40)
    (estimate : (1-bad)*(25/432)*(9/16) - bad/16 ≤ r) :
    1/40 < r := by
  linarith

/-- Last scalar step of the out-of-range phase test. -/
theorem twoSigns (pos neg ref : ℝ)
    (hp : 3*(3/4)*(14/1000*(7/480)-11/1000*(17/1440)) < pos-ref)
    (hn : 3*(3/4)*(14/1000*(7/480)-11/1000*(17/1440)) < ref-neg) :
    334375/1000000000 < pos-neg := by
  linarith

end ReciprocalSeam.JointField
