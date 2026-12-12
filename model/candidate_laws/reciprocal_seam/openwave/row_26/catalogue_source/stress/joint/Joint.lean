import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Signed exterior readings. Incidence, displacements, reference and finite code
bounds are checked separately on the catalogue aperture. -/
namespace ReciprocalSeam.OutsideSum
set_option autoImplicit false

/-- The two face circulations have zero voltage. Their four omitted spokes
are paired by Gauss at the two endpoints. -/
theorem eliminate (z v a b q : ℝ) (circulation : z + a + b + 2*v = 0)
    (gauss : a+b=2*v-q) : z = q-4*v := by linarith

noncomputable def shift (z m raw : ℝ) := z^2 + 2*z*m + raw

theorem same_noise (lo hi p q x y : ℝ) :
    shift hi p x - shift hi q y - (shift lo p x - shift lo q y) =
      2*(hi-lo)*(p-q) := by
  unfold shift
  ring

/-- Stationarity of the first two incident moments suffices at each wait.
The two raw pulse moments can depend on the wait. -/
theorem calibration (lo hi p q x y z w : ℝ)
    (hz : hi - lo = -4*z) (hw : w = z/12)
    (hm : p-q = -43/34) :
    (shift hi p x - shift hi q y - (shift lo p x - shift lo q y))/2 =
      1032/17 * w := by
  rw [same_noise, hz, hw, hm]
  ring

theorem capacity_sign (entropy rate k : ℝ) (h : entropy + rate = 0)
    (hk : 1075/62424 ≤ k) (err : k - entropy ≤ 1/1250) :
    rate < -16/1000 := by linarith

theorem complete_sign (entropy k : ℝ) (hk : k ≤ -2639/2500000)
    (err : entropy-k ≤ 1/4000) : entropy < -1/1250 := by linarith

assert_no_sorry eliminate
assert_no_sorry same_noise
assert_no_sorry calibration
assert_no_sorry capacity_sign
assert_no_sorry complete_sign
end ReciprocalSeam.OutsideSum
