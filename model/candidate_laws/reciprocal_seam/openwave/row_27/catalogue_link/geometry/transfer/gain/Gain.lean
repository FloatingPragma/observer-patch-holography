import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.LocalGain
set_option autoImplicit false

noncomputable def angle (g a q E w : ℝ) := a-g*((E+w+q)^2-(E+w)^2)

/-- The common part can contain any fixed endpoint price or phase origin. -/
theorem opposite (g a q E : ℝ) :
    angle g a q E 1 - angle g a q E (-1) = -4*q*g := by
  unfold angle
  ring

theorem visible (g a b c d : ℝ)
    (first : |a-b| ≤ g) (second : |c-d| ≤ g) :
    |(a-c)-(b-d)| ≤ 2*g := by
  obtain ⟨p,q⟩ := abs_le.mp first
  obtain ⟨r,s⟩ := abs_le.mp second
  apply abs_le.mpr
  constructor <;> linarith

theorem product (h e c : ℝ) (hc : c ≠ 0) :
    (h*c)*(e/c) = h*e := by
  rw [mul_assoc, mul_div_cancel₀ _ hc]

theorem injected :
    (4:ℝ)*3*(1025/1024/108-1/108) = 1/9216 := by norm_num

assert_no_sorry opposite
assert_no_sorry visible
assert_no_sorry product
assert_no_sorry injected
end ReciprocalSeam.LocalGain
