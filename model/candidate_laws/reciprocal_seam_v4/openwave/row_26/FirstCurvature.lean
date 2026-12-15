import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One regional curvature contraction, with no fit of a force.
All derivatives refer to the same normalized preparation transfer,
boundary convention and proper-volume path. -/
namespace ReciprocalSeam.FirstCurvature

/-- Ordinary capacity saturation has the opposite sign from stationarity
of the generalized entropy. Saturating both requires a vanishing source. -/
theorem two_saturations (s a η : ℝ)
    (capacity : s - η*a = 0) (generalized : s + η*a = 0) :
    s = 0 ∧ η*a = 0 := by
  constructor <;> linarith

/-- d is the mean exterior log-multiplicity slope. An independently
calibrated equality d = ηa at fixed volume transfers stationarity.
Here d may differ from ηa by a controlled amount. -/
theorem completion (s d a η e₁ e₂ : ℝ)
    (budget : |s + d| ≤ e₁) (area : |d - η*a| ≤ e₂) :
    |s + η*a| ≤ e₁ + e₂ := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp budget
  obtain ⟨h₃,h₄⟩ := abs_le.mp area
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- k is the lower bound on the modular slope from the prepared field.
es controls stationarity, eb the field-to-entropy error, ea the
fixed-volume small-ball area error. C is positive for a nonempty ball. -/
theorem one_direction (k s a η C G eb es ea : ℝ)
    (hη : 0 < η) (hC : 0 < C)
    (source : k - eb ≤ s)
    (balance : |s + η*a| ≤ es)
    (geometry : |a + C*G| ≤ ea)
    (margin : eb + es + η*ea < k) :
    0 < G := by
  have lower := (abs_le.mp geometry).1
  have upper := (abs_le.mp balance).2
  have weighted := mul_le_mul_of_nonneg_left lower hη.le
  have pos : 0 < η*C*G := by linarith
  exact pos_of_mul_pos_right pos (mul_pos hη hC).le

/-- Without stationarity a fixed geometry is compatible even with
a strictly positive, perfectly known modular signal. -/
theorem fixed_area_control (k η : ℝ) (hk : 0 < k) :
    (0:ℝ) < |k + η*0| := by simpa [abs_of_pos hk] using hk

/-- The residual for a measured reference-normalized derivative adds
the temperature and geometric contributions with their own units. -/
theorem lower_bound (k s a η C G eb es ea : ℝ)
    (hη : 0 ≤ η) (source : k-eb ≤ s)
    (balance : |s + η*a| ≤ es)
    (geometry : |a + C*G| ≤ ea) :
    k-eb-es-η*ea ≤ η*C*G := by
  have lower := mul_le_mul_of_nonneg_left (abs_le.mp geometry).1 hη
  have upper := (abs_le.mp balance).2
  linarith

assert_no_sorry two_saturations
assert_no_sorry completion
assert_no_sorry one_direction
assert_no_sorry fixed_area_control
assert_no_sorry lower_bound

end ReciprocalSeam.FirstCurvature
