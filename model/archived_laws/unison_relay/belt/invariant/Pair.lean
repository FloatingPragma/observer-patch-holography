import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
The phase comparison at 11 assumes a calibrated triplet rotation and
a unit doublet contribution. Its phase, including central transport,
can vary arbitrarily between gates or sources. It must reverse exactly
between the two preparations within one setting.
-/
namespace UnisonRelay.Belt.Invariant

theorem cancel_phase {a b c s u v p q : ℝ}
    (norm : a^2+b^2 = 3/5) (cross : a*b = 1/5)
    (rotation : c^2+s^2 = 1) (unit : u^2+v^2 = 1)
    (first : 4*p = (a+b*c+u)^2+(-b*s+v)^2)
    (second : 4*q = (a+b*c-u)^2+(-b*s-v)^2) :
    p+q = (4+c)/5 := by
  have rot := congrArg (fun z : ℝ => b^2*z) rotation
  have mix := congrArg (fun z : ℝ => c*z) cross
  dsimp at rot mix
  linarith

/-- An additive laboratory error on each probability must be counted twice. -/
theorem bracket {p q c l h l' h' ε : ℝ}
    (identity : p+q = (4+c)/5)
    (first : l-ε ≤ p ∧ p ≤ h+ε) (second : l'-ε ≤ q ∧ q ≤ h'+ε) :
    5*(l+l'-2*ε)-4 ≤ c ∧ c ≤ 5*(h+h'+2*ε)-4 := by
  constructor <;> linarith

assert_no_sorry cancel_phase
assert_no_sorry bracket
end UnisonRelay.Belt.Invariant
