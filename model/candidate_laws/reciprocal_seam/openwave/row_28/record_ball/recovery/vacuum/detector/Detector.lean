import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar steps after the exact two-copy spectral calculation. -/
namespace ReciprocalSeam.Detector
set_option autoImplicit false

/-- H ≥ m(1-P) for the sum H of the three dark inputs.
a is tr(E P), b is tr(E (1-P)), z the squared Frobenius distance.
The exact matrix calculation supplying these inputs is separate. -/
theorem stability {a b z m ε δ : ℝ}
    (hm : 0 < m)
    (dark : m*b ≤ 3*ε)
    (bright : 9/64 - δ ≤ (9/64)*(a+b))
    (effect : z ≤ 1-a+b) :
    z ≤ 64*δ/9 + 6*ε/m := by
  have hb : 2*b ≤ 6*ε/m := (le_div_iff₀ hm).mpr (by linarith)
  linarith

theorem exact_response {a b z m : ℝ}
    (hm : 0 < m)
    (dark : m*b ≤ 0)
    (bright : 9/64 ≤ (9/64)*(a+b))
    (effect : z ≤ 1-a+b) (hz : 0 ≤ z) :
    z = 0 := by
  have h := stability (m:=m) (ε:=0) (δ:=0) (a:=a) (b:=b) (z:=z) hm
    (by linarith) (by linarith) effect
  simp at h
  exact le_antisymm h hz

/-- The scale is stationary under simultaneous dilution. -/
theorem stationary (u w x y z b : ℝ) (hb : b ≠ 0) :
    ((b*w)^2 - (b*x)^2 - (b*y)^2 - (b*z)^2)/(b*u)^2 =
      (w^2 - x^2 - y^2 - z^2)/u^2 := by
  rw [show (b*w)^2 - (b*x)^2 - (b*y)^2 - (b*z)^2 =
      b^2*(w^2-x^2-y^2-z^2) by ring, mul_pow]
  exact mul_div_mul_left _ _ (pow_ne_zero 2 hb)

assert_no_sorry stability
assert_no_sorry exact_response
assert_no_sorry stationary
end ReciprocalSeam.Detector
