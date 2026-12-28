import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace OPH.BaryonRelease

/-- Independent diagonal channel bounds subtract at most one modulus per
incident mixing block in each row. This bound is applied to every pair. -/
theorem two_channels (u v b : ℝ) (hb : 0 ≤ b) :
    -b*(u^2+v^2) ≤ -2*b*u*v := by
  nlinarith [mul_nonneg hb (sq_nonneg (u-v))]

/-- The largest singular-vector comparison with measured lower and upper
block endpoints bounds the entire subspace, regardless of degeneracy. -/
theorem angle_bound {s a e T E v : ℝ} (hs : 0 ≤ s)
    (lower : T ≤ a) (upper : e ≤ E) (gap : 0 < T-E)
    (matrix_element : s*(a-e) ≤ v) : s ≤ v/(T-E) := by
  apply (le_div_iff₀ gap).2
  exact (mul_le_mul_of_nonneg_left (sub_le_sub lower upper) hs).trans matrix_element

end OPH.BaryonRelease
