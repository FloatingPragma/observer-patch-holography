import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Algebra of the exterior detector. The measured preparations,
metric calculation and physical interpretation are separate. -/
namespace Spindle.Outside

/-- With J free contacts the expected signed sum is c(4-J). -/
theorem read_count (J c : ℝ) (h : c ≠ 0) :
    4 - (c * (4 - J)) / c = J := by
  rw [mul_div_cancel_left₀ _ h]
  ring

/-- On each side of a matched pair choose a uniformly weighted appointment.
The reference contributes agreements. The test contributes disagreements. -/
theorem matched (J J₀ c : ℝ) :
    ((1 - c * (4 - J) / 4) / 2 + (1 + c * (4 - J₀) / 4) / 2) / 2 =
    1 / 2 + c * (J - J₀) / 16 := by ring

/-- An entropy cost and a concave area with the same converted slope
give a saturated generalized entropy ceiling, with loss at least KL. -/
theorem ceiling (S S₀ A A₀ Q Q₀ d η m kl : ℝ)
    (price : 0 ≤ η) (cal : η*m=d)
    (stock : S-S₀ = -d*(Q-Q₀)-kl)
    (tangent : A-A₀ ≤ m*(Q-Q₀)) :
    S+η*A ≤ S₀+η*A₀-kl := by
  have h := mul_le_mul_of_nonneg_left tangent price
  rw [← mul_assoc η m, cal] at h
  linarith

/-- A fixed conversion cannot send unequal area changes per entropy
unit to the same nonzero reading. -/
theorem common_price (a b k u : ℝ) (pos : 0 < u)
    (unequal : a ≠ b) (h₁ : k*a = u) (h₂ : k*b = u) : False := by
  have hn : k ≠ 0 := by
    intro h
    rw [h, zero_mul] at h₁
    linarith
  exact unequal (mul_left_cancel₀ hn (h₁.trans h₂.symm))

assert_no_sorry read_count
assert_no_sorry matched
assert_no_sorry ceiling
assert_no_sorry common_price
#print axioms read_count
#print axioms matched
#print axioms ceiling
#print axioms common_price
end Spindle.Outside
