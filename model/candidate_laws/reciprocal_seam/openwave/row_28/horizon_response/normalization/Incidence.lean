import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The finite harmonic relation and the lapse comparison. The incidence
and common optical patch are physical premises. -/
namespace ReciprocalSeam.Incidence
set_option autoImplicit false

/-- In the A,B,P frame, ST meets the axis along the difference A−B.
The last homogeneous coordinate of that difference is b−a. -/
theorem harmonic {a b d : ℝ} (x : (b-a)*d = b*(-a)-a*b) :
    a*d = b*(d+2*a) := by linarith

/-- A single one-sided reading on the interior station puts it at
or beyond the limiting fraction 1/3. -/
theorem interior {b q : ℝ} (hb : 0 < b)
    (lapse : q^2 = 1-b^2) (meter : q^2 ≤ 8/9) :
    1/3 ≤ b := by
  by_contra! h
  nlinarith [mul_pos (sub_pos.mpr h) (by linarith : 0 < 1/3+b)]

/-- The two outer endpoints need no lapse or equal-radius postulate. -/
theorem pins_both {a b d : ℝ} (ha : 0 < a) (hd : 0 < d)
    (aMax : a ≤ 1) (dMax : d ≤ 1)
    (line : a*d=b*(d+2*a)) (meter : 1/3 ≤ b) :
    a = 1 ∧ d = 1 ∧ b = 1/3 := by
  have hab : 0 ≤ (b-1/3)*(d+2*a) :=
    mul_nonneg (sub_nonneg.mpr meter) (by linarith)
  have ha' := mul_nonneg hd.le (sub_nonneg.mpr aMax)
  have hd' := mul_nonneg ha.le (sub_nonneg.mpr dMax)
  have aa : d*(1-a) = 0 := by linarith
  have dd : a*(1-d) = 0 := by linarith
  have ar : a = 1 := by linarith [(mul_eq_zero.mp aa).resolve_left hd.ne']
  have dr : d = 1 := by linarith [(mul_eq_zero.mp dd).resolve_left ha.ne']
  rw [ar,dr] at line
  exact ⟨ar,dr,by linarith⟩

theorem common_shell {a b q err : ℝ} (ha : 0 < a)
    (line : a*a=b*(a+2*a)) (lapse : q^2 = 1-b^2)
    (upper : q^2 ≤ 8/9+err) : 1-9*err ≤ a^2 := by
  have h : a*(a-3*b) = 0 := by linarith
  have ha' : a=3*b := sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left ha.ne')
  rw [ha']
  linarith

assert_no_sorry harmonic
assert_no_sorry interior
assert_no_sorry pins_both
assert_no_sorry common_shell
end ReciprocalSeam.Incidence
