import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Restricted identifiability of the scale of a round information metric from
two fixed-volume slopes. s is sin² χ, z is Φ(χ). The geometric derivatives
are hypotheses here. The unknown cost is in units of the flag gain.
-/
namespace Thread.RadiusGain

noncomputable def slope (q m dm s z : ℝ) : ℝ :=
  s - q * dm / m * (s - z)

/-- At two nonproportional radii a common conversion forces m'/m = 1/q.
This includes the case m'=0, for which the hypotheses are inconsistent. -/
theorem twoSizes (q m dm c s t z w : ℝ)
    (nonzero : m ≠ 0) (sep : s*w ≠ t*z)
    (one : slope q m dm s z = c*dm*z)
    (two : slope q m dm t w = c*dm*w) :
    q * dm = m := by
  unfold slope at one two
  have h : (1 - q*dm/m)*(s*w-t*z)=0 := by
    linear_combination w * one - z * two
  have ratio := (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr sep)
  exact (div_eq_one_iff_eq nonzero).mp (sub_eq_zero.mp ratio).symm

theorem proportional (q d s z : ℝ) (n : d*q ≠ 0) :
    slope q (d*q) d s z = z := by
  unfold slope
  rw [mul_comm q d, div_self n]
  ring

theorem jointFails (q c s t z w : ℝ) (qp : 0 < q) (sep : s*w ≠ t*z)
    (one : slope q (1+q) 1 s z = c*1*z)
    (two : slope q (1+q) 1 t w = c*1*w) : False := by
  have h := twoSizes q (1+q) 1 c s t z w (by linarith) sep one two
  linarith

assert_no_sorry twoSizes
assert_no_sorry proportional
assert_no_sorry jointFails

end Thread.RadiusGain
