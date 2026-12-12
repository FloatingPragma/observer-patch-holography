import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One charged birth. Real polarization coordinates use the exchange action
as the time parameter. The gap and the impulse sign come from the same
two-word generator. No continuum, vacuum or clock identification is assumed. -/

namespace ReciprocalSeam.Birth

abbrev Vec := ℝ × ℝ × ℝ

def drift (d : ℝ) (v : Vec) : Vec :=
  (-d * v.2.1, d * v.1 + v.2.2, -v.2.1)

def scale (a : ℝ) (v : Vec) : Vec := (a * v.1, a * v.2.1, a * v.2.2)

def odd : Vec := (-1,0,0)

theorem frequency (d : ℝ) (v : Vec) :
    drift d (drift d (drift d v)) = scale (-(1+d^2)) (drift d v) := by
  simp only [drift, scale, Prod.mk.injEq]
  constructor
  · ring
  · constructor <;> ring

theorem stationary (d : ℝ) : (drift d (drift d odd)).2.2 = 0 ↔ d = 0 := by
  simp [drift, odd]

noncomputable def mean (d : ℝ) : Vec := (-(1/(1+d^2)), 0, d/(1+d^2))

theorem projected (d : ℝ) : drift d (mean d) = (0,0,0) := by
  have h : 0 < 1+d^2 := by nlinarith [sq_nonneg d]
  simp [drift, mean]
  field_simp
  ring

theorem impulse (d a : ℝ) :
    drift (d - a/3) (mean d) = (0, a/(3*(1+d^2)), 0) := by
  have h : 0 < 1+d^2 := by nlinarith [sq_nonneg d]
  simp [drift, mean]
  field_simp
  ring

noncomputable def fraction (d s : ℝ) := (1+d^2)/(1+d^2+s^2)

theorem half (d s : ℝ) :
    1/2 < fraction d s ↔ s^2 < 1+d^2 := by
  have h : 0 < 1+d^2+s^2 := by nlinarith [sq_nonneg d, sq_nonneg s]
  rw [fraction, lt_div_iff₀ h]
  constructor <;> intro h' <;> linarith

theorem crossing (d s : ℝ) :
    fraction d s = 1/2 ↔ s^2 = 1+d^2 := by
  have h : 0 < 1+d^2+s^2 := by nlinarith [sq_nonneg d, sq_nonneg s]
  rw [fraction, div_eq_iff h.ne']
  constructor <;> intro h' <;> linarith

assert_no_sorry frequency
assert_no_sorry stationary
assert_no_sorry projected
assert_no_sorry impulse
assert_no_sorry half
assert_no_sorry crossing
end ReciprocalSeam.Birth
