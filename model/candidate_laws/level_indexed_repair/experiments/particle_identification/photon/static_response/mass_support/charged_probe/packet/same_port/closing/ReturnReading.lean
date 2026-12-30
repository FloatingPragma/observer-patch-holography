import Mathlib.Tactic

namespace OPH.PacketClosing

/-- The additive bill for a grant at X is the unit. A grant at Y costs t.
    Closing each owner after the outward and return payments gives these two
    differences against the common quiet closing. -/
theorem return_readings {t x₁ y₁ x₂ y₂ : ℝ}
    (hx₁ : x₁ = 1-t) (hy₁ : y₁ = t)
    (hx₂ : x₂ = 2-t) (hy₂ : y₂ = t-1) :
    x₁+y₁=1 ∧ x₂+y₂=1 ∧ x₂-x₁=1 ∧ y₂-y₁=-1 := by
  subst_vars
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

/-- At fixed unit gain, simultaneous error ≤ ε on a zero outward
    crossing and final Y reading two implies ε ≥ 3/2. -/
theorem minimum_error {t ε : ℝ} (middle : |t| ≤ ε) (last : |(t-1)-2| ≤ ε) :
    3/2 ≤ ε := by
  have a := (abs_le.mp middle).2
  have b := (abs_le.mp last).1
  linarith

theorem midpoint_attains :
    |(3/2 : ℝ)| = 3/2 ∧ |((3/2 : ℝ)-1)-2| = 3/2 := by norm_num

end OPH.PacketClosing
