import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailGrowth

/-- The change of optical branch increases earlier-to-final compression
    ratios in the indicated order. -/
theorem factor (x y c d : ℝ) (hxy : y ≤ x) (hcd : c ≤ d) :
    (1+c*x)*(1+d*y) ≤ (1+d*x)*(1+c*y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hxy) (sub_nonneg.mpr hcd)]

/-- An AM-GM bound on the prompt product is sufficient. -/
theorem prompt (u v : ℝ) : u*v ≤ (u^2+v^2)/2 := by
  nlinarith [sq_nonneg (u-v)]

/-- Contradiction from the two observed matrices and the necessary
    launch bound under the direct rate. -/
theorem direct (x d b : ℝ) (hd : 0 ≤ d) (hb : 0 ≤ b)
    (he : b ≤ 0.002398 + 0.000041)
    (hobs : 0.00217 ≤ x - 0.105*d + 300*b^2)
    (hopt : x ≤ 0.101*d + 0.0000001) : False := by
  nlinarith [sq_le_sq' (show -(0.002398+0.000041) ≤ b by linarith) he]

/-- Independent bound through the reconstructed return. -/
theorem return_bound (x b : ℝ) (hb : 0 ≤ b)
    (he : b ≤ 0.002398 + 0.000041)
    (hobs : 0.02971 ≤ x + 0.000232 + 200*b^2) : 0.02828 < x := by
  nlinarith [sq_le_sq' (show -(0.002398+0.000041) ≤ b by linarith) he]

/-- For the positive apertures the negative phase cycle requires
    a Bessel bound that even the first four dates exceed. -/
theorem summed (x y : ℝ) (hx : 1 < x) (hy : y ≤ x)
    (hs : x^2 ≤ y) : False := by nlinarith

assert_no_sorry factor
assert_no_sorry prompt
assert_no_sorry direct
assert_no_sorry return_bound
assert_no_sorry summed

end ReciprocalSeamV4.RailGrowth
