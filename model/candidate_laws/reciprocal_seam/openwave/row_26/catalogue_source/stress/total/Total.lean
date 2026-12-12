import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Two independent voltage contrasts and the dressed exchange. -/
namespace ReciprocalSeam.FieldAndMatter
set_option autoImplicit false

noncomputable def response (p q : ℝ) (f : ℝ → ℝ) : ℝ :=
  (q-p) * f (1/2+5/204) - 2*q*f (1/2) + (q+p)*f (1/2-5/204)

noncomputable def second (s z : ℝ) : ℝ :=
  ((z-1/3)^2+s-(z^2+s))/2

noncomputable def third (s z : ℝ) : ℝ :=
  ((z-1/3)^3+3*s*(z-1/3)-(z^3+3*s*z))/2

theorem recover (p q s : ℝ) :
    3 * response p q (second s) / (2*(5/204)) = p ∧
    (response p q (second s) - response p q (third s)) / (5/204)^2 = q := by
  unfold response second third
  constructor <;> ring

theorem matched (p q constant v c : ℝ) :
    (q-p)*(constant+v*c/2) - 2*q*(constant+v/2) +
      (q+p)*(constant+v*c/2) = q*v*(c-1) := by ring

theorem mismatch (s : ℝ) :
    2*(s-2/4)-3*(s-3/4)+(s-2/4) = 3/4 := by ring

/-- Positive and negative parts have masses 7/5 and 2/5 in units of the sum. -/
theorem weighted (e h d a b : ℝ) (ha : -7*d*e/5 ≤ a) (ha' : a ≤ 7*d*e/5)
    (hb : -2*d*e/5 ≤ b) (hb' : b ≤ 2*d*e/5) :
    -(9/5)*d*e ≤ (h*e+a-b)-h*e ∧ (h*e+a-b)-h*e ≤ (9/5)*d*e := by
  constructor <;> linarith

assert_no_sorry recover
assert_no_sorry matched
assert_no_sorry mismatch
assert_no_sorry weighted
end ReciprocalSeam.FieldAndMatter
