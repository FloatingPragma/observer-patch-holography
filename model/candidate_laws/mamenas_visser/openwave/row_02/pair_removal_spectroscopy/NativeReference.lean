import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.NativeReference

/-- The observable charged relocation gaps compare two placements in the
same total inventory. Turning their difference into complete connected
work also requires the change in the reference's loading cost. -/
theorem reference_cost (e : ℝ → ℝ → ℝ → ℝ) :
    (e 1 1 0 - e 0 1 0) - (e 1 0 0 - e 0 0 0) =
      ((e 1 1 0 - e 0 1 1) - (e 1 0 0 - e 0 0 1)) +
      ((e 0 1 1 - e 0 1 0) - (e 0 0 1 - e 0 0 0)) := by
  ring

/-- Calibrating the reference's internal spectral spacings is compatible
with arbitrary changes of the energy reference between total inventories.
In particular a quadratic count term cancels in both observed placements. -/
theorem relocation_invariant (e : ℝ → ℝ → ℝ → ℝ) (f : ℝ → ℝ) (b : ℝ) :
    (e 1 b 0 + f (1 + b + 0)) - (e 0 b 1 + f (0 + b + 1)) =
      e 1 b 0 - e 0 b 1 := by
  have h : 1 + b + 0 = 0 + b + 1 := by ring
  rw [h]
  ring

/-- The same unobservable change shifts the loading-cost contrast by its
second difference. Thus it shifts the desired connected work as well. -/
theorem reference_shift (e : ℝ → ℝ → ℝ → ℝ) (f : ℝ → ℝ) :
    ((e 0 1 1 + f 2) - (e 0 1 0 + f 1)) -
        ((e 0 0 1 + f 1) - (e 0 0 0 + f 0)) =
      ((e 0 1 1 - e 0 1 0) - (e 0 0 1 - e 0 0 0)) +
        (f 2 - 2 * f 1 + f 0) := by
  ring

end OPH.MamenasVisser.NativeReference
