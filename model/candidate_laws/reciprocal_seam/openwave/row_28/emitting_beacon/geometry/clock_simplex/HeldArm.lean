import Mathlib

namespace OPH.HeldArm

/-- Two static chart alternatives predict distinct outcomes in the same
    second-tick clock test. The guard is one eighth of the local unit.
    Geometry and free-clock attachment are separate physical premises. -/
theorem compare_to_second_tick :
    ((2 : ℚ) + 1/8)^2 < 65679/10000 ∧
      (1747/500 : ℚ) < (2 - 1/8)^2 := by norm_num

/-- Substituting two remote ordinal differences for proper intervals
    before constructing a Gram matrix makes every entry an outer product. -/
theorem collapsed_version_gap_gram (v w : ℚ) :
    ((v-w)^2 - v^2 - w^2)/2 = -(v*w) := by ring

end OPH.HeldArm
