import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Necessary scalar checks for an inertial interpretation of the cut response.
The symmetric-stress law and mechanical boost calibration are hypotheses. -/

namespace ReciprocalSeam.Row02.CutBoost
set_option autoImplicit false

/-- Apply any linear reading to the duration-normalized moment change.
    A common inertial momentum gives the same answer at both counts. -/
theorem equal_response {X : Type*} [AddCommGroup X] [Module ℝ X]
    (f : X →ₗ[ℝ] ℝ) (K K₁ K₂ P : X)
    (first : K₁ - K = (1/3 : ℝ) • P) (second : K₂ - K = (2/3 : ℝ) • P) :
    3 * f (K₁-K) = (3/2) * f (K₂-K) := by
  rw [first, second, map_smul, map_smul, smul_eq_mul, smul_eq_mul]
  ring

/-- On the measured geometry r and t are the two quadratic forms on a
    nonconstant profile. Their strict bounds follow from the two exact
    positive definite minors checks on the five-dimensional quotient. -/
theorem response_window {r t : ℝ} (hr : 0 < r)
    (lower : (18/5)*r < t) (upper : t < 8*r) :
    0 < r/18 ∧ (5/9)*(r/18) < r/18-t/324 ∧
      r/18-t/324 < (4/5)*(r/18) := by
  constructor
  · linarith
  constructor <;> linarith

/-- Neither a free scale nor a different placement on the six links can
    make the held response agree with the first on this class. -/
theorem held_gap {a b gain gap : ℝ} (positive : 0 < a)
    (smaller : b < (4/5)*a) (priced : 0 < gap) (fit : gain*a = gap) :
    gap/5 < gap-gain*b := by
  have hp : 0 < gain := by
    by_contra! h
    have := mul_nonpos_of_nonpos_of_nonneg h positive.le
    linarith
  linarith only [fit, mul_lt_mul_of_pos_left smaller hp]

end ReciprocalSeam.Row02.CutBoost
