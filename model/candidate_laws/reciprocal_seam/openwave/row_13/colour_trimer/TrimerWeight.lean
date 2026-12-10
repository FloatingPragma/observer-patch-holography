import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.TrimerWeight

/-- If the other levels begin at the threshold, a work upper bound gives a
lower bound on the weight of the isolated line. All energies use one gap. -/
theorem spectral_weight (w ground rest work upper : ℝ)
    (hwo : w ≤ 1) (hg : ground < 1)
    (hr : 1 ≤ rest) (mean : w*ground + (1-w)*rest ≤ work)
    (cal : work ≤ upper) :
    (1-upper)/(1-ground) ≤ w := by
  apply (div_le_iff₀ (by linarith : 0 < 1-ground)).2
  nlinarith [mul_nonneg (sub_nonneg.mpr hwo) (sub_nonneg.mpr hr)]

/-- For the infinite nearest-neighbour colour-exchange comparison a pair
bound of 1−c² and its separated single of energy 2c² cost at least one. -/
theorem pair_single_floor (c pair : ℝ) (h : 1-c^2 ≤ pair) :
    1 ≤ pair + 2*c^2 := by nlinarith [sq_nonneg c]

end ReciprocalSeam.TrimerWeight
