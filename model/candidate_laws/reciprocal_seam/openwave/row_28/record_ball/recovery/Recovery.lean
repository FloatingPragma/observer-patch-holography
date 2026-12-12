import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar part of the continuation comparison. All fractions refer to the
original trials. No identification with physical clock or area units. -/
namespace ReciprocalSeam.Recovery
open Real
set_option autoImplicit false

theorem bounds (u s p q : ℝ) :
    (p - u ≥ s ∧ u - q ≥ s) ↔ (u+s ≤ p ∧ q ≤ u-s) := by
  constructor <;> rintro ⟨h,k⟩ <;> constructor <;> linarith

theorem last (u q : ℝ) (h : u-q ≥ u) : q ≤ 0 := by linarith

theorem parity (u x y z : ℝ) :
    4 * ((u+z)/2 * ((u-z)/2) - ((x/2)^2 + (y/2)^2)) =
      u^2 - (x^2 + y^2 + z^2) := by ring

theorem time (u s : ℝ) (h : 0 < u-s) (k : 0 < u+s) :
    (-log (u-s) - -log (u+s))/2 = log ((u+s)/(u-s))/2 ∧
    (-log (u-s) + -log (u+s))/2 = -log (u^2-s^2)/2 := by
  rw [log_div k.ne' h.ne', show u^2-s^2 = (u-s)*(u+s) by ring,
    log_mul h.ne' k.ne']
  constructor <;> ring

/-- l = du/u, t = dt, d = dr, a = squared angular differential. -/
theorem stationary (r l t d a : ℝ) (h : 1-r^2 ≠ 0)
    (hl : l = -t + r*d/(1-r^2)) :
    l^2 - ((r*l+d)^2 + r^2*a) =
      (1-r^2)*t^2 - d^2/(1-r^2) - r^2*a := by
  rw [hl]
  field_simp
  ring

/-- A continuous quadratically normalized clock on the central ray
fixes all timelike stationary ratios with the parity rule. -/
theorem proportional (u v f : ℝ) (hu : u ≠ 0) :
    ((u-f*u)^2 - (v-f*v)^2) / u^2 =
      (1-f)^2 * (1-(v/u)^2) := by
  field_simp

theorem contrast :
    (4:ℝ)/9 - (5/8)*(4/9) = 1/6 ∧ (4:ℝ)/9 - (7/8)*(4/9) = 1/18 := by
  constructor <;> ring

/-- With the stationary hand per log loss as the time standard,
the multiplier of the cone form is determined. -/
theorem conformal (u r F : ℝ) (hu : u ≠ 0) (hr : 1-r^2 ≠ 0)
    (standard : F*(u^2-(u*r)^2) = 1-r^2) :
    F = 1/u^2 := by
  apply (eq_div_iff (pow_ne_zero 2 hu)).mpr
  apply mul_right_cancel₀ hr
  calc
    _ = F*(u^2-(u*r)^2) := by ring
    _ = _ := by rw [standard, one_mul]

/-- Inward comparison along the last ray for a proper fraction f. -/
theorem generator (u f : ℝ) (hu : 0 < u) (hf : 0 < f) (hl : f < 1) :
    u/u = (f*u)/(f*u) ∧ 0 < -log (f*u) - -log u ∧
      (u-f*u)^2 - (u-f*u)^2 = 0 := by
  have h := mul_pos hf hu
  rw [div_self hu.ne', div_self h.ne', log_mul hf.ne' hu.ne']
  exact ⟨rfl, by linarith [log_neg hf hl], sub_self _⟩

theorem equalRemoval :
    ((7:ℝ)/16 - 3/16) / (7/16) = 4/7 ∧
    ((5:ℝ)/16 - 3/16) / (5/16) = 2/5 ∧
    ((1:ℝ)/8 / (3/8))^2 = 4*((1:ℝ)/8 / (3/4))^2 := by
  refine ⟨?_,?_,?_⟩ <;> ring

assert_no_sorry conformal
assert_no_sorry generator
assert_no_sorry equalRemoval
assert_no_sorry bounds
assert_no_sorry last
assert_no_sorry parity
assert_no_sorry time
assert_no_sorry stationary
assert_no_sorry proportional
assert_no_sorry contrast
end ReciprocalSeam.Recovery
