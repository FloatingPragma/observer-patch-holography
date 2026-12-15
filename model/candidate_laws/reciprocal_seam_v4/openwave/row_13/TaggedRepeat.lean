import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Conditional repeat after two gaps are recorded at nine. The support
enumeration and the detuned contact bounds are external premises. -/

namespace ReciprocalSeam.TaggedRepeat

noncomputable section

/-- The constant half-transfer comparison. The vacancy needs three moves. -/
theorem half :
    (1/4 : ℝ) * ((1 - (1/2)^3) * (1/4) + (1/2)^3 * (3/4)) = 5/64 := by
  norm_num

/-- A branch has two required stays on the right and either two on
the left, or the complement of two transfers. These bounds can also
be averaged over unknown charge patterns. -/
theorem products (x y : ℝ)
    (hx : 1/2 ≤ x) (ux : x ≤ 50272/100000)
    (hy : 1/2 ≤ y) (uy : y ≤ 50272/100000) :
    1/4 ≤ x*y ∧ x*y ≤ (50272/100000 : ℝ)^2 ∧
    3/4 ≤ 1-(1-x)*(1-y) ∧ 1-(1-x)*(1-y) ≤ 1-(49728/100000 : ℝ)^2 := by
  have lo := mul_le_mul hx hy (by norm_num : (0:ℝ) ≤ 1/2) (by linarith : 0 ≤ x)
  have hi := mul_le_mul ux uy (by linarith : 0 ≤ y) (by norm_num : (0:ℝ) ≤ 50272/100000)
  have alt := mul_le_mul (show 49728/100000 ≤ 1-x by linarith)
    (show 49728/100000 ≤ 1-y by linarith) (by norm_num : (0:ℝ) ≤ 49728/100000)
    (by linarith : 0 ≤ 1-x)
  have top := mul_le_mul (show 1-x ≤ 1/2 by linarith)
    (show 1-y ≤ 1/2 by linarith) (by linarith : 0 ≤ 1-y) (by norm_num : (0:ℝ) ≤ 1/2)
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

/-- h is the normalized weight with 447 vacant. a,b are the conditional
two-gap rates in the occupied and vacant alternatives, respectively.
Only bounds on the branch rates are used. -/
theorem repeat_window (h a b : ℝ)
    (hl : (49728/100000 : ℝ)^3 ≤ h) (hu : h ≤ 1/8)
    (al : 1/16 ≤ a) (au : a ≤ (50272/100000 : ℝ)^4)
    (bl : 3/16 ≤ b)
    (bu : b ≤ (50272/100000 : ℝ)^2 * (1-(49728/100000 : ℝ)^2)) :
    7787/100000 < (1-h)*a+h*b ∧ (1-h)*a+h*b < 7967/100000 := by
  have u : 0 ≤ h := by linarith
  have v : 0 ≤ 1-h := by linarith
  constructor
  · linarith only [hl, mul_le_mul_of_nonneg_left al v, mul_le_mul_of_nonneg_left bl u]
  · linarith only [hu, mul_le_mul_of_nonneg_left au v, mul_le_mul_of_nonneg_left bu u]

assert_no_sorry half
assert_no_sorry products
assert_no_sorry repeat_window
end

end ReciprocalSeam.TaggedRepeat
