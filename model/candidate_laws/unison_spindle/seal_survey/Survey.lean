import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional implications for the Spindle comparisons. The instrument
calibration, harmonic estimates and the small ball expansion are separate. -/

namespace Spindle.Survey

/-- d is angular distance, b the norm of the response difference,
and u the norm reconstructed from the response. -/
theorem separate (d b u c e L : ℝ) (h : 0 < d) (gap : e < c)
    (lower : c*d ≤ u + e*d) (upper : u ≤ L*b) (hL : 0 < L) :
    0 < b := by
  have a := mul_pos (sub_pos.mpr gap) h
  by_contra! bad
  have t := mul_nonpos_of_nonneg_of_nonpos hL.le bad
  nlinarith

/-- If the radius is l (1 + b l² + ...), holding the volume fixed
gives 3 b = R / 30. This determines the relative area correction. -/
theorem area (R b : ℝ) (h : 3*b = R/30) :
    2*b - R/18 = -R/30 := by linarith

/-- A negative entropy change and positive area price need negative
scalar curvature slope when the leading area response is the one used. -/
theorem required (S A R k price : ℝ) (loss : S < 0)
    (scale : 0 < k) (gain : 0 < price)
    (areaLaw : A = -k*R) (balance : S + price*A = 0) :
    R < 0 := by
  by_contra! bad
  have h : A ≤ 0 := by
    rw [areaLaw]
    exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr scale.le) bad
  linarith [mul_nonpos_of_nonneg_of_nonpos gain.le h]

/-- Even allowing a common negative price cannot reconcile opposite
area responses for two strictly negative entropy slopes. -/
theorem incompatible (S T A B price : ℝ) (s : S < 0) (t : T < 0)
    (a : 0 < A) (b : B < 0) (first : S + price*A = 0)
    (second : T + price*B = 0) : False := by
  rcases le_total price 0 with h|h
  · linarith [mul_nonpos_of_nonpos_of_nonneg h a.le]
  · linarith [mul_nonpos_of_nonneg_of_nonpos h b.le]

/-- Even a differentiable rescaling of lengths depending on the branch
probability cannot give two negative curvature slopes at the same reference
if the curvatures have opposite signs and both unscaled slopes are positive. -/
theorem common_scale (R T r t u : ℝ) (high : 0 < R) (low : T < 0)
    (rise : 0 < r) (rise' : 0 < t) (first : r - 2*u*R < 0)
    (second : t - 2*u*T < 0) : False := by
  rcases le_total u 0 with h|h
  · nlinarith [mul_nonpos_of_nonpos_of_nonneg h high.le]
  · nlinarith [mul_nonpos_of_nonneg_of_nonpos h low.le]

assert_no_sorry common_scale
#print axioms common_scale
assert_no_sorry separate
assert_no_sorry area
assert_no_sorry required
assert_no_sorry incompatible
#print axioms separate
#print axioms required
#print axioms incompatible

end Spindle.Survey
