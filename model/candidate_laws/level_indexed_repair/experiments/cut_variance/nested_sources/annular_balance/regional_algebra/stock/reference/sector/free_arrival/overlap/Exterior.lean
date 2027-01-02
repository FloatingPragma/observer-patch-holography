import Std

/-! Two corrected shell readings in one entropy scale. All radii here are
surveyed quantities, never contact counts. k = 4πη U / c_light². -/
open Lean.Grind
namespace OPH.ExteriorReadings

variable {R : Type} [CommRing R]

/-- The common part of three entropy slopes cancels. -/
theorem extra_information (a b c x y z k : R)
    (inner : b*y - a*x = k*(b^2 - a^2))
    (outer : c*z - b*y = k*(c^2 - b^2)) :
    k*(b-a)*(c-b)*(c-a) = c*(b-a)*(z-y) - a*(c-b)*(y-x) := by
  grind

variable [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [OrderedRing R]

/-- Distinct ordered radii. All three completed records distinguish the
same preparations, with no further conditional entropy response. -/
theorem common_reading_zero (a b c s k : R) (ab : a < b) (bc : b < c)
    (inner : b*s - a*s = k*(b^2 - a^2))
    (outer : c*s - b*s = k*(c^2 - b^2)) : k = 0 := by
  have identity := extra_information a b c s s s k inner outer
  have p := OrderedRing.mul_pos (show 0 < b-a by grind) (show 0 < c-b by grind)
  have q := OrderedRing.mul_pos p (show 0 < c-a by grind)
  by_cases hk : 0 < k
  · have := OrderedRing.mul_pos hk q
    grind
  by_cases h : k < 0
  · have := OrderedRing.mul_pos (show 0 < -k by grind) q
    grind
  grind

/-- One side of the uniform error bound. Negate all readings for the other. -/
theorem error_floor (a b c s k x y z ε : R)
    (ha : 0 < a) (ab : a < b) (bc : b < c)
    (hx : x ≤ s+ε) (hy : s-ε ≤ y) (hz : z ≤ s+ε)
    (inner : b*y - a*x = k*(b^2 - a^2))
    (outer : c*z - b*y = k*(c^2 - b^2)) :
    k*(b-a)*(c-b) ≤ 2*b*ε := by
  have identity := extra_information a b c x y z k inner outer
  have p := OrderedRing.mul_nonneg (show 0 ≤ c by grind) (show 0 ≤ b-a by grind)
  have q := OrderedRing.mul_nonneg (show 0 ≤ a by grind) (show 0 ≤ c-b by grind)
  have h₁ := OrderedRing.mul_le_mul_of_nonneg_left (show z-y ≤ 2*ε by grind) p
  have h₂ := OrderedRing.mul_le_mul_of_nonneg_left (show x-y ≤ 2*ε by grind) q
  by_cases h : k*(b-a)*(c-b) ≤ 2*b*ε
  · exact h
  have := OrderedRing.mul_pos (show 0 < k*(b-a)*(c-b) - 2*b*ε by grind)
    (show 0 < c-a by grind)
  grind

#print axioms extra_information
#print axioms common_reading_zero
#print axioms error_floor

end OPH.ExteriorReadings
