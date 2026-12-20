import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Travel bounds are conditional on the same static geometry in the paired
interventions. The early availability allowances are in boundary periods.
-/

namespace UnisonRelay.Timing

theorem offset_free {d a b e f : ℝ}
    (ab : d ≤ 1 + b - a + e) (ba : d ≤ 1 + a - b + f) :
    d ≤ 1 + (e+f)/2 := by linarith

/-- For a chord or broken chord of length L, the optical travel time
obeys d ≥ L/Nmax for a static interior with nonnegative mass. -/
theorem peak {d a b e f L N : ℝ} (pos : 0 < N)
    (optical : L ≤ N*d)
    (ab : d ≤ 1 + b - a + e) (ba : d ≤ 1 + a - b + f) :
    L ≤ N*(1 + (e+f)/2) :=
  optical.trans (mul_le_mul_of_nonneg_left (offset_free ab ba) pos.le)

/-- The radial null energy condition supplies the separate bound on N. -/
theorem compactness {B L C N : ℝ} (l : 0 ≤ L)
    (h : L ≤ N*B) (c : C ≤ 1) (radial : (1-C)*N^2 ≤ 1) :
    (1-C)*L^2 ≤ B^2 := by
  have h' : L^2 ≤ (N*B)^2 := by nlinarith
  have a := mul_le_mul_of_nonneg_left h' (sub_nonneg.mpr c)
  have d := mul_le_mul_of_nonneg_right radial (sq_nonneg B)
  nlinarith

assert_no_sorry offset_free
assert_no_sorry peak
assert_no_sorry compactness
end UnisonRelay.Timing
