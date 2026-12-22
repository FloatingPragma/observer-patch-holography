import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.AdvanceMeter

/-- Sum the two meter indications in a terminal outcome with two interfering
    route amplitudes. Here x and y are their separate squared norms and z is
    the real part of their inner product. -/
theorem unread_bin (a b x y z : ℝ) (h : a ^ 2 + b ^ 2 = 1) :
    (a ^ 2 * x + b ^ 2 * y + 2 * a * b * z)
        + (b ^ 2 * x + a ^ 2 * y + 2 * a * b * z)
      = (2 * a * b) * (x + y + 2 * z) + (1 - 2 * a * b) * (x + y) := by
  calc
    _ = (a ^ 2 + b ^ 2) * (x + y) + 4 * a * b * z := by ring
    _ = _ := by rw [h]; ring

/-- A symmetric square-root advance meter with correct response probability p
    reports a gain 2p−1 and leaves a route overlap 2√p√(1−p). -/
theorem gain_visibility (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) :
    (2 * p - 1) ^ 2 + (2 * Real.sqrt p * Real.sqrt (1 - p)) ^ 2 = 1 := by
  have hclear : 0 ≤ 1 - p := sub_nonneg.mpr hp'
  calc
    _ = (2 * p - 1) ^ 2 + 4 * (Real.sqrt p) ^ 2 * (Real.sqrt (1 - p)) ^ 2 := by ring
    _ = 1 := by rw [Real.sq_sqrt hp, Real.sq_sqrt hclear]; ring

end OPH.MamenasVisser.AdvanceMeter
