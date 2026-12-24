import Mathlib.Data.Real.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Ring

namespace Crossing.Hinge
noncomputable def power (c x y : ℝ) : ℝ := (x^2 + y^2 - c*x*y)/(1 - c^2/4)

theorem lifetime (c x y : ℝ) :
    power c y (c*y-x) = power c x y := by
  unfold power
  congr 1
  ring

theorem separate (x y p q c d : ℝ) (hne : c ≠ d) :
    ((x+p)+((c*y-x)+(d*q-p))-d*(y+q))/(c-d) = y := by
  apply (div_eq_iff (sub_ne_zero.mpr hne)).2
  ring

theorem starting_phase (c x : ℝ) (hne : 1-c^2/4 ≠ 0) :
    power c x (c*x/2) = x^2 := by
  unfold power
  apply (div_eq_iff hne).2
  ring

-- N = 5 a₁ and M = 5 a₆ are integral from the signed transport.
-- N+M = 5 q. A home has three baseline deposits, then one per reversal.
theorem detector : ∀ n m w : ZMod 2, n + m = 5*(3+w) → n^2 + m^2 - 3 = w := by
  decide

#print axioms lifetime
#print axioms separate
#print axioms starting_phase
#print axioms detector
end Crossing.Hinge

