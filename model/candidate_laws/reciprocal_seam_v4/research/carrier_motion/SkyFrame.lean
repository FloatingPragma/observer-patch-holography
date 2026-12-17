import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SkyFrame

/-- Multiply the phase by the side sign. h is the absolute height,
z the axial direction cosine and q the signed transverse projection. -/
theorem direction (h z q : ℝ) (hl : 0.5256 ≤ h) (hu : h ≤ 0.5259)
    (zl : 0.995 ≤ z) (zu : z ≤ 1) (hQ : |q| ≤ 0.191) :
    0.331 ≤ h*z+q ∧ h*z+q ≤ 0.717 := by
  obtain ⟨l,r⟩ := abs_le.mp hQ
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr zl)]
  · nlinarith [mul_nonneg (show 0 ≤ h by linarith) (sub_nonneg.mpr zu)]

theorem phase (y k δ : ℝ) (yl : 0.331 ≤ y) (yu : y ≤ 0.717)
    (kl : 2.9 ≤ k) (ku : k ≤ 3.1) (hd : |δ| ≤ 0.1) :
    |k*y+δ-Real.pi/2| ≤ 0.76 := by
  obtain ⟨l,r⟩ := abs_le.mp hd
  apply abs_le.mpr
  constructor
  · nlinarith [Real.pi_lt_d2, mul_nonneg (sub_nonneg.mpr kl) (sub_nonneg.mpr yl)]
  · nlinarith [Real.pi_gt_d2, mul_nonneg (sub_nonneg.mpr ku) (show 0 ≤ y by linarith)]

theorem signed (x : ℝ) (hx : |x-Real.pi/2| ≤ 0.76) : 0.71 ≤ Real.sin x := by
  have c := Real.one_sub_sq_div_two_le_cos (x := x-Real.pi/2)
  rw [Real.cos_sub, Real.cos_pi_div_two, Real.sin_pi_div_two] at c
  obtain ⟨l,r⟩ := abs_le.mp hx
  nlinarith [mul_nonneg (sub_nonneg.mpr l) (sub_nonneg.mpr r)]

/-- The positive angular quadrature need not be uniform. -/
theorem add (a w r f : ℝ) (prev : 0.71*a ≤ r) (hw : 0 ≤ w)
    (hf : 0.71 ≤ f) : 0.71*(a+w) ≤ r+w*f := by
  nlinarith [mul_nonneg hw (sub_nonneg.mpr hf)]

theorem allowance (a r leak : ℝ) (ha : 0 < a) (sig : 0.71*a ≤ r)
    (hl : |leak| ≤ 0.10*a) : 0 < 0.61*a ∧ 0.61*a ≤ r+leak := by
  obtain ⟨l,_⟩ := abs_le.mp hl
  constructor <;> linarith

assert_no_sorry direction
assert_no_sorry phase
assert_no_sorry signed
assert_no_sorry add
assert_no_sorry allowance
end ReciprocalSeamV4.SkyFrame
