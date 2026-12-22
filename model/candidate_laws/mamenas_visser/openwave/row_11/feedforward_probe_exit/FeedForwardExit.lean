import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.FeedForwardExit

/-- Two equally frequent sign classes have opposite conditional contrasts.
    Leaving the physical detector in place gives the common half rate. -/
theorem transparent_rate (overlap positive negative : ℝ)
    (hp : positive = (1 - overlap) / 2) (hn : negative = (1 + overlap) / 2) :
    (positive + negative) / 2 = 1 / 2 := by
  rw [hp, hn]
  ring

/-- A calibrated exchange of the two whole registers in the negative
    sign class complements that class's detector frequency. -/
theorem aligned_rate (overlap positive negative : ℝ)
    (hp : positive = (1 - overlap) / 2) (hn : negative = (1 + overlap) / 2) :
    (positive + (1 - negative)) / 2 = (1 - overlap) / 2 := by
  rw [hp, hn]
  ring

/-- Triggering the same physical exchange on the positive signs instead
    gives the opposite contrast when both signs are retained. -/
theorem reversed_rate (overlap positive negative : ℝ)
    (hp : positive = (1 - overlap) / 2) (hn : negative = (1 + overlap) / 2) :
    ((1 - positive) + negative) / 2 = (1 + overlap) / 2 := by
  rw [hp, hn]
  ring

end OPH.MamenasVisser.FeedForwardExit
