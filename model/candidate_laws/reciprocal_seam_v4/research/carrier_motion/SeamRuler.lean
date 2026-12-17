import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamRuler

/-- Consecutive differences in one finite row with no earlier terms. -/
theorem taps (x y z : ℝ) :
    x+(y-x)=y ∧ x+(y-x)+(z-y)=z ∧ x+(y-x)+(z-y)-z=0 := by
  constructor
  · ring
  constructor <;> ring

/-- The characteristic quadratic in a primitive basis. -/
theorem symbol (u v w p q : ℝ) :
    u*p^2+v*q^2+w*(p-q)^2 = (u+w)*p^2-2*w*p*q+(v+w)*q^2 := by ring

/-- Two zero off-diagonals and equal diagonals of the measured product
force the other two taps once the first tap has been read. -/
theorem held (a b c u v w : ℝ) (h : c-b ≠ 0)
    (h₀ : (u+w)*b-w*c=0)
    (h₁ : -w*a+(v+w)*b=0)
    (h₂ : (u+w)*a-w*b= -w*b+(v+w)*c) :
    w=u*b/(c-b) ∧ v=u*(a-b)/(c-b) := by
  constructor
  · apply (eq_div_iff h).mpr
    linarith
  · apply (eq_div_iff h).mpr
    linarith

/-- Equal measured field taps force the equilateral material shape
if a single speed is to account for all directions. -/
theorem shape (a b c u : ℝ) (hu : u ≠ 0)
    (h₀ : (u+u)*b-u*c=0) (h₁ : -u*a+(u+u)*b=0) :
    a=2*b ∧ c=2*b := by
  constructor
  · apply sub_eq_zero.mp
    exact (mul_eq_zero.mp (show u*(a-2*b)=0 by linarith)).resolve_left hu
  · apply sub_eq_zero.mp
    exact (mul_eq_zero.mp (show u*(c-2*b)=0 by linarith)).resolve_left hu

noncomputable def baseline (g x y : ℝ) := x^2+y^2+2*g*x*y

theorem lengths (g x y z : ℝ) (hg : 0 ≤ g)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z)
    (h : baseline g x y = baseline g x z) : y=z := by
  unfold baseline at h
  have h₁ : (y-z)*(y+z+2*g*x)=0 := by linarith
  have h₂ : 0 < y+z+2*g*x := by nlinarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp h₁).resolve_right h₂.ne')

theorem speed (g l : ℝ) :
    (2/9)*baseline g l l - (1/9)*(1+g)*l^2=(1+g)*l^2/3 := by
  unfold baseline
  ring

/-- The arbitrary common change of material unit survives. -/
theorem scale (t a b c u : ℝ) (ht : t ≠ 0) (h : c-b ≠ 0) :
    u*(t*a-t*b)/(t*c-t*b)=u*(a-b)/(c-b) ∧
    u*(t*b)/(t*c-t*b)=u*b/(c-b) := by
  rw [← mul_sub, ← mul_sub]
  constructor <;> field_simp

assert_no_sorry taps
assert_no_sorry symbol
assert_no_sorry held
assert_no_sorry shape
assert_no_sorry lengths
assert_no_sorry speed
assert_no_sorry scale

end ReciprocalSeamV4.SeamRuler
