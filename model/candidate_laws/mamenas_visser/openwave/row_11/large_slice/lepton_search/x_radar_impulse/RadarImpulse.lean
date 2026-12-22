import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.NormNum

namespace OPH.MamenasVisser.XRadarImpulse

/-- The three side projections are measured in turns on a closed equilateral
chart, so the third projection is minus the first two. -/
def record {Result : Type*} (observe : ℚ → Result) (u v : ℚ) : Result × Result × Result :=
  (observe u, observe v, observe (-u - v))

/-- The inverse Gram matrix for two unit directed sides with inner product
-1/2 gives this squared impulse in units of 2πℏ per side length. -/
def lengthSquared (u v : ℚ) : ℚ := (4 / 3) * (u^2 + u*v + v^2)

/-- Two lifts agree in every full-side phase reader with one-turn period. -/
theorem matching_records {Result : Type*} (observe : ℚ → Result)
    (period : ∀ x : ℚ, observe (x + 1) = observe x) :
    record observe (1 / 3) (1 / 3) = record observe (4 / 3) (1 / 3) := by
  have first : observe (4 / 3) = observe (1 / 3) := by
    convert period (1 / 3) using 1
    norm_num
  have third : observe (-(1 / 3) - (1 / 3)) = observe (-(4 / 3) - (1 / 3)) := by
    convert period (-(4 / 3) - (1 / 3)) using 1
    norm_num
  unfold record
  rw [first, third]

theorem distinct_lengths :
    lengthSquared (1 / 3) (1 / 3) = 4 / 9 ∧
    lengthSquared (4 / 3) (1 / 3) = 28 / 9 := by
  norm_num [lengthSquared]

/-- Square impulse cannot be recovered from these records over the stated
lift domain. Adding any other reading that agrees on the pair preserves
the obstruction. -/
theorem no_impulse_decoder {Result Extra : Type*} (observe : ℚ → Result)
    (period : ∀ x : ℚ, observe (x + 1) = observe x) (extra : ℚ → ℚ → Extra)
    (same : extra (1 / 3) (1 / 3) = extra (4 / 3) (1 / 3)) :
    ¬ ∃ decode : (Result × Result × Result) → Extra → ℚ,
        ∀ u v, decode (record observe u v) (extra u v) = lengthSquared u v := by
  rintro ⟨decode, onRecord⟩
  have first := onRecord (1 / 3) (1 / 3)
  rw [matching_records observe period, same, onRecord] at first
  rw [distinct_lengths.1, distinct_lengths.2] at first
  norm_num at first

/-- Half of the first side has a half-turn separation between the two
lifts, so a phase reader there can distinguish this pair. -/
theorem half_side_difference : ((4 / 3 : ℚ) / 2) - ((1 / 3 : ℚ) / 2) = 1 / 2 := by
  norm_num

end OPH.MamenasVisser.XRadarImpulse
