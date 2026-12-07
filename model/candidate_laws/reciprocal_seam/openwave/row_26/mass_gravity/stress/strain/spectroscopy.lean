import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! The measured transverse Bloch axes of a Y-prepared neutral dimer determine
both its exchange and its diagonal detuning at an independently clocked angle. -/
namespace OPH.RamseyDimer

/-- Each frequency branch can read the total splitting without resolving
how much comes from an endpoint detuning. Three bases retain that information. -/
theorem transverse_power (j d w t : ℝ) (hw : w ≠ 0)
    (split : w^2 = j^2 + d^2) :
    (-d * Real.sin (w*t) / w)^2 + (-j * Real.sin (w*t) / w)^2 =
      Real.sin (w*t)^2 := by
  field_simp
  linear_combination -Real.sin (w*t)^2 * split

theorem recover_components (x z s w j d : ℝ) (hs : s ≠ 0) (hw : w ≠ 0)
    (readX : x = -d*s/w) (readZ : z = -j*s/w) :
    -z*w/s = j ∧ -x*w/s = d := by
  rw [readX, readZ]
  constructor <;> field_simp

/-- The imbalance responds to the difference between the withdrawn loads;
removing equal loads on both sides of the dimer preserves the splitting. -/
theorem exchange_and_detuning (leftLoad rightLoad j : ℝ) :
    ((leftLoad - rightLoad)^2 + j^2) - j^2 = (leftLoad-rightLoad)^2 := by ring

end OPH.RamseyDimer
