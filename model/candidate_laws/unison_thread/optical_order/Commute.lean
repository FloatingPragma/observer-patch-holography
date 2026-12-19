import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Only the finite inequalities and polynomial identities are checked here.
The bin identification, common optical times, continuum geometry and
differentiation used in the interpretation are hypotheses or separate proofs.
-/

namespace Thread.OpticalOrder

variable {x y z b r c c' r' b' : ℝ}
variable {p q s t p' q' s' t' : ℝ}

/-- A lower chain A→B→A→C→A and an upper chain A→C→A→B→A.
The letters p,q are outbound and return times for B, s,t for C.
Compare the same directed leg on the two chains at different launches. -/
theorem variation
    (l₁ : b < x + p) (l₂ : r < b + q) (l₃ : c < r + s) (l₄ : y < c + t)
    (u₁ : x + s' ≤ c') (u₂ : c' + t' ≤ r') (u₃ : r' + p' ≤ b') (u₄ : b' + q' ≤ z) :
    y - z < (p - p') + (q - q') + (s - s') + (t - t') := by
  linarith

/-- Fixed directed delays force the lower chain to end earlier. -/
theorem commute
    (l₁ : b < x + p) (l₂ : r < b + q) (l₃ : c < r + s) (l₄ : y < c + t)
    (u₁ : x + s ≤ c') (u₂ : c' + t ≤ r') (u₃ : r' + p ≤ b') (u₄ : b' + q ≤ z) :
    y < z := by
  linarith

/-- Positive gaps still contradict fixed delays with closed bounds. -/
theorem closed
    (l₁ : b ≤ x + p) (l₂ : r ≤ b + q) (l₃ : c ≤ r + s) (l₄ : y ≤ c + t)
    (u₁ : x + s ≤ c') (u₂ : c' + t ≤ r') (u₃ : r' + p ≤ b') (u₄ : b' + q ≤ z) :
    y ≤ z := by
  linarith

/-- The normalized volume moment, the endpoint and the derivative with
respect to epsilon of the area at fixed volume for the specified profile.
P denotes π. The final identity is multiplied through by R². -/
theorem profile (P R : ℝ) :
    ((5 : ℝ) / 5 - 21 / 7 + 18 / 9 = 0) ∧
    ((5 : ℝ) - 21 + 18 = 2) ∧
    4 * P * R ^ 2 * (2 / 3) * 2 * R ^ 2 = -(4 * P * R ^ 4 / 15) * (-20) := by
  refine ⟨by norm_num, by norm_num, ?_⟩
  ring

assert_no_sorry variation
assert_no_sorry commute
assert_no_sorry closed
assert_no_sorry profile

end Thread.OpticalOrder
