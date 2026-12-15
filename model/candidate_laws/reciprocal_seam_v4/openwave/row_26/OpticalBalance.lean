import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite consequences of the integrated optical balance on a static annulus.
The geometry, fixed areal radii, integration and matched endpoint readings
are hypotheses. Here q = √(1−r²), y = 1/q and Z = δlog N + M/(r q²).
The same integration constant C must apply throughout the annulus. -/
namespace ReciprocalSeam.OpticalBalance

/-- A measured residual at one pair of radii fixes the error in D at any
radius where the integrated optical relation holds. -/
theorem residual (yu yv ΔZ C r q D M : ℝ)
    (ends : ΔZ = (yv - yu) * C) (profile : q * (D - M) = r^3 * C) :
    (yv - yu) * q * (D - M) = r^3 * ΔZ := by
  linear_combination (yv - yu) * profile - r^3 * ends

/-- Zero residual removes the common mode. The acceleration is the change
from the reference reading at release, on the observer's proper clock. -/
theorem release (yu yv ΔZ C r q D M acc : ℝ)
    (distinct : yu ≠ yv) (hr : 0 < r) (hq : 0 < q)
    (ends : ΔZ = (yv - yu) * C) (matched : ΔZ = 0)
    (profile : q * (D - M) = r^3 * C) (motion : D = -(r^2) * acc) :
    C = 0 ∧ D = M ∧ acc = -M / r^2 := by
  have hc : C = 0 := (mul_eq_zero.mp (ends.symm.trans matched)).resolve_left
    (sub_ne_zero.mpr distinct.symm)
  rw [hc, mul_zero] at profile
  have hd := sub_eq_zero.mp ((mul_eq_zero.mp profile).resolve_left hq.ne')
  refine ⟨hc, hd, (eq_div_iff (pow_ne_zero 2 hr.ne')).mpr ?_⟩
  rw [← hd, motion]
  ring

/-- In the optically isotropic control H = 0, hitting D = M twice forces
zero source strength. Only positivity and the ordering of q are needed. -/
theorem isotropic (u v qu qv M C : ℝ) (hu : 0 < u) (uv : u < v)
    (hvq : 0 < qv) (order : qv < qu)
    (inner : C * u^3 / qu - 2 * M * qu^2 = 0)
    (outer : C * v^3 / qv - 2 * M * qv^2 = 0) :
    M = 0 := by
  have huq := hvq.trans order
  have i := (div_eq_iff huq.ne').mp (sub_eq_zero.mp inner)
  have o := (div_eq_iff hvq.ne').mp (sub_eq_zero.mp outer)
  have lt : qv * u < qu * v :=
    (mul_lt_mul_of_pos_right order hu).trans (mul_lt_mul_of_pos_left uv huq)
  have cubes : (qv * u)^3 < (qu * v)^3 :=
    pow_lt_pow_left₀ lt (mul_pos hvq hu).le (by norm_num)
  have zero : 2 * M * ((qv * u)^3 - (qu * v)^3) = 0 := by
    linear_combination v^3 * i - u^3 * o
  have twice := (mul_eq_zero.mp zero).resolve_right (sub_ne_zero.mpr cubes.ne)
  exact (mul_eq_zero.mp twice).resolve_left (by norm_num)

assert_no_sorry residual
assert_no_sorry release
assert_no_sorry isotropic

end ReciprocalSeam.OpticalBalance
