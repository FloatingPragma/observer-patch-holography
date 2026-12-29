import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace AnnularFunding

def mark (phase : Bool) : ℚ := if phase then 1/2 else -(1/2)

theorem disagreement_increment (a b : Bool) :
    (if a = b then (0 : ℚ) else -2 * mark a) = mark b - mark a := by
  cases a <;> cases b <;> norm_num [mark]

theorem agreement_increment (a b : Bool) :
    (if a = b then -2 * mark a else (0 : ℚ)) = -(mark a + mark b) := by
  cases a <;> cases b <;> norm_num [mark]

-- Multiplying the empirically checked covariance by 16 gives the left sides.
theorem constant_on_two_classes (x y : ℤ) (h : 4*x - 4*y = 0) : x = y := by
  omega

-- x,y,z are integer counts of early annular payments. Only one home can
-- distinguish classes y,z from its earlier book. A budget below four forces
-- their difference below four, whatever deterministic local gates are used.
theorem constant_below_four (x y z : ℤ) (h : 4*x + y - 5*z = 0)
    (low : -4 < y-z) (high : y-z < 4) : x = z ∧ y = z := by
  omega

-- These class values are signed excesses after subtracting half the fixed load.
theorem calibrated_four_grants :
    (8*(-1) + 2*4 + 6*0 : ℚ)/16 = 0 ∧
    (4*(-1) + 1*4 - 5*0 : ℚ)/16 = 0 ∧
    (8*(-1)^2 + 2*4^2 + 6*0^2 : ℚ)/16 = 5/2 := by
  norm_num

theorem square_of_additive_reading (c a : ℚ) :
    (c+a)^2 = c^2 + a^2 + 2*c*a := by ring

end AnnularFunding
