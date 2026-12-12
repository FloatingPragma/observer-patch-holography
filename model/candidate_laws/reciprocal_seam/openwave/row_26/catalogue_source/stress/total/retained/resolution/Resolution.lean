import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signed comparison of two retained voltage readings with no radius assignment. -/
namespace ReciprocalSeam.RetainedResolution
set_option autoImplicit false

noncomputable def det (a b c : ℝ) := a*b-c^2

theorem response (a b c t : ℝ) :
    det (a+87*t/85) (b-540*t/85) (c-216*t/85) =
    det a b c + t*(303*b-324*a-216*(a+b-2*c))/85 - t^2*93636/7225 := by
  unfold det
  ring

theorem uniform (a b c : ℝ) (ha : 18/5 < a) (hb : b < 43/5)
    (hd : 38/5 < a+b-2*c) :
    (303*b-324*a-216*(a+b-2*c))/85 < -2 := by linarith

theorem twoSigns (a b c t : ℝ) :
    det (a+87*t/85) (b-540*t/85) (c-216*t/85) -
    det (a-87*t/85) (b+540*t/85) (c+216*t/85) =
    2*t*(87*b-540*a+432*c)/85 := by
  unfold det
  ring

theorem oppositeCosts (v : ℝ) :
    ((6+v)/36 + (6-v)/36)/2 = 1/6 := by ring

assert_no_sorry response
assert_no_sorry uniform
assert_no_sorry twoSigns
assert_no_sorry oppositeCosts
end ReciprocalSeam.RetainedResolution
