import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The signed shifts of two lines with a common momentum calibration.
The input is a pair of expansions in t = q² with continuous fourth-order
coefficients at rest. No smoothness assumption on the momentum chart. -/

namespace ReciprocalSeam.PairAction

open Filter
open scoped Topology

theorem mismatch (a b x y m M : ℝ) (hm : 0 ≤ m) (hb : 0 < b)
    (slope : y*a < x*b) (balance : m*a = M*b) :
    a^2-b^2 ≤ (a^2+2*m*x)-(b^2+2*M*y) := by
  have h : 0 ≤ b*(m*x-M*y) := by
    linarith only [mul_le_mul_of_nonneg_left slope.le hm, congrArg (fun t => y * t) balance]
  have := nonneg_of_mul_nonneg_right h hb
  linarith

/-- Neither constant zero offsets nor a common nonlinear ruler can produce
both increments on a neighbourhood of the resting pitch. -/
theorem no_shared_momentum (a b m M : ℝ) (X Y : ℝ → ℝ)
    (hm : 0 ≤ m) (hb : 0 < b) (ha : b < a)
    (slope : Y 0*a < X 0*b)
    (hx : ContinuousAt X 0) (hy : ContinuousAt Y 0)
    (same : ∀ᶠ t in 𝓝[>] (0 : ℝ),
      (t*(a+t*X t))^2 + 2*m*(t*(a+t*X t))
      = (t*(b+t*Y t))^2 + 2*M*(t*(b+t*Y t))) : False := by
  let f := fun t : ℝ =>
    ((a+t*X t)^2+2*m*X t)-((b+t*Y t)^2+2*M*Y t)
  have cont : ContinuousAt f 0 := by
    unfold f
    fun_prop
  have reduced : ∀ᶠ t in 𝓝[>] (0 : ℝ), t*f t = 2*(M*b-m*a) := by
    filter_upwards [self_mem_nhdsWithin, same] with t ht eq
    apply mul_left_cancel₀ (ne_of_gt (show 0 < t from ht))
    unfold f
    linear_combination eq
  have h := tendsto_nhds_unique_of_eventuallyEq
    ((continuousAt_id.mul cont).continuousWithinAt (s := Set.Ioi 0))
    tendsto_const_nhds reduced
  have balance : m*a = M*b := by
    simp at h
    linarith
  have vanishes : ∀ᶠ t in 𝓝[>] (0 : ℝ), f t = 0 := by
    filter_upwards [self_mem_nhdsWithin, reduced] with t ht eq
    exact (mul_eq_zero.mp (show t * f t = 0 by linarith)).resolve_left
      (ne_of_gt (show 0 < t from ht))
  have zero := tendsto_nhds_unique_of_eventuallyEq
    (cont.continuousWithinAt (s := Set.Ioi 0)) tendsto_const_nhds vanishes
  simp [f] at zero
  have pos := mul_pos (sub_pos.mpr ha) (add_pos (lt_trans hb ha) hb)
  linarith only [pos, zero, mismatch a b (X 0) (Y 0) m M hm hb slope balance]

/-- If the two masses share a zero between the lines, their sum is twice
the half-gap g. The leading calibration is then unique. -/
theorem leading_assignment (a b m M g : ℝ) (s : m+M=2*g) (h : m*a=M*b) :
    (a+b)*m = 2*g*b ∧ (a+b)*M = 2*g*a := by
  constructor
  · linear_combination h + b*s
  · linear_combination -h + a*s

assert_no_sorry mismatch
assert_no_sorry no_shared_momentum
assert_no_sorry leading_assignment

end ReciprocalSeam.PairAction
