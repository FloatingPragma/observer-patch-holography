import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace WholeScreen

/-- Entries M_ij,M_ki,M_kj,M_ii for disjoint aperture profiles.
    Means x,y,z and raw second moment v. Gains l,r at i, m at k, s at j. -/
theorem eliminate (x y z v l m r s : ℝ) :
    let a := (-l*s*x*y) * (-m*r*z*x)
    let b := (l*r*(v-x^2)) * (-m*s*z*y)
    a*v = (a-b)*x^2 := by dsimp; ring

/-- A single flat local profile has area fraction t. -/
theorem flat (gain t : ℝ) :
    (gain*t)^2 = (gain^2*t)*t := by ring

/-- A normalized sum of participation fractions forces zero uncovered
    fraction even when the three incident profiles have unknown gains. -/
theorem coverage {a b c s t u missing : ℝ}
    (closed : a+b+c = 1)
    (measure : s+t+u+missing = 1)
    (cs₁ : a ≤ s) (cs₂ : b ≤ t) (cs₃ : c ≤ u) (pos : 0 ≤ missing) :
    missing = 0 ∧ a = s ∧ b = t ∧ c = u := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

/-- Add weight t and extend every launch by its old mean on that weight.
    Its centred covariance, in extensive units, stays unchanged. -/
theorem enlarged (w t x y j : ℝ) :
    (j + t*x*y) - (w+t)*x*y = j - w*x*y := by ring

assert_no_sorry eliminate
assert_no_sorry flat
assert_no_sorry coverage
assert_no_sorry enlarged
end WholeScreen
