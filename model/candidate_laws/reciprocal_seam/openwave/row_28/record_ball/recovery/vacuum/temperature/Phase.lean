import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Necessary conditions for timing a single oscillator.
The field model, moment calculations and thermal reading are separate. -/
namespace ReciprocalSeam.Temperature
set_option autoImplicit false

noncomputable def radius (x y gain : ℝ) : ℝ := ((x+y)^2 + gain*(x-y)^2)/4

theorem gain_from_first {x gain : ℝ} (hx : x < 1)
    (h : radius 1 x gain = 1) : gain = (3+x)/(1-x) := by
  have hpos : 0 < 1-x := by linarith
  apply (eq_div_iff hpos.ne').mpr
  apply mul_left_cancel₀ hpos.ne'
  unfold radius at h
  linarith only [h]

theorem residual {x y : ℝ} (hx : x < 1) :
    1 - radius x y ((3+x)/(1-x)) = (1-y)*(y-x^2-x+1)/(1-x) := by
  have hpos : 0 < 1-x := by linarith
  unfold radius
  field_simp
  ring

theorem no_turn {x y gain : ℝ} (hx : x < 1) (hy : y < 1)
    (spread : x^2+x-1 < y) (first : radius 1 x gain = 1) :
    radius x y gain < 1 := by
  rw [gain_from_first hx first]
  have h := residual (x:=x) (y:=y) hx
  have hpos : 0 < (1-y)*(y-x^2-x+1)/(1-x) :=
    div_pos (mul_pos (by linarith) (by linarith)) (by linarith)
  linarith

theorem variance (μ m : ℝ) :
    (1-μ/3+m/81) - ((1-μ/9)^2+(1-μ/9)-1) = (m-μ^2)/81 := by ring

assert_no_sorry gain_from_first
assert_no_sorry residual
assert_no_sorry no_turn
assert_no_sorry variance
end ReciprocalSeam.Temperature
