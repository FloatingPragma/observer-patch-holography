import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace LoopTime

/-- Residue certificate for d²+6dm+m² with at least one odd input.
The value depends only on the two residues modulo 16. -/
theorem fourth_residue : ∀ m d : Fin 16,
    (m.val % 2 = 1 ∨ d.val % 2 = 1) →
    (d.val^2 + 6*d.val*m.val + m.val^2) % 16 ≠ 0 := by
  decide

/-- A distinct positive integer duration pair with ratios 2 or 3
cannot occur on all three edges of a time triple. -/
theorem no_three {a b c : ℕ} (ha : 0 < a)
    (ab : b = 2*a ∨ b = 3*a) (bc : c = 2*b ∨ c = 3*b)
    (ac : c = 2*a ∨ c = 3*a) : False := by
  rcases ab with ab|ab <;> rcases bc with bc|bc <;>
    rcases ac with ac|ac <;> omega

/-- n and y are the two areas in corners at times T and 2T,
respectively. M is the horizon area in corners. -/
theorem deficit {n y M : ℝ}
    (relation : y * (M+n)^2 = 4*n*M^2) :
    (4*n-y)*(M+n)^2 = 4*n^2*(2*M+n) := by
  linarith only [relation]

assert_no_sorry fourth_residue
assert_no_sorry no_three
assert_no_sorry deficit
end LoopTime
