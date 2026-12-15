import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two independently measured entropy slopes. The geometric assumptions enter
as first-order implications on the entire two-dimensional variation plane.
The coefficients come from matched_sources.py. No geometric hypothesis is
asserted of the prepared exchange by this file. -/

namespace ReciprocalSeam.MeasuredRank

/-- Along any direction invisible to both the area and the volume of a region,
first-order stationarity with a nonzero conversion forces a zero switch slope. -/
theorem invisible {x y u v a b c d η k : ℝ} (hk : k ≠ 0)
    (balance : ∀ s t : ℝ, c*s + d*t = 0 →
      η*(a*s + b*t) = k*(u*s + v*t))
    (area : a*x + b*y = 0) (vol : c*x + d*y = 0) :
    u*x + v*y = 0 := by
  have hz := balance x y vol
  rw [area, mul_zero] at hz
  exact (mul_eq_zero.mp hz.symm).resolve_left hk

/-- One area test when neither preparation holds the volume fixed alone. -/
theorem volume_test {u v a b c d η k : ℝ}
    (balance : ∀ s t : ℝ, c*s + d*t = 0 →
      η*(a*s + b*t) = k*(u*s + v*t)) :
    η*(a*d - b*c) = k*(u*d - v*c) := by
  have h := balance d (-c) (by ring)
  linear_combination h

theorem measured :
    (449/18816 : ℝ)*(-150925/4816896) - (-2265/1605632)*(701/18816)
      = -4500145/6473908224 := by
  norm_num

/-- A single scalar cannot predict both groups' areas and volumes smoothly.
If its differential vanishes on a direction, so do all four differentials.
Apply invisible to each group. This includes a scalar stationary at the blank. -/
theorem one_scalar {p q u v w z : ℝ} (rank : u*z - v*w ≠ 0)
    (loss : ∀ s t : ℝ, p*s + q*t = 0 →
      u*s + v*t = 0 ∧ w*s + z*t = 0) : False := by
  have h := loss q (-p) (by ring)
  have hp : (u*z - v*w)*p = 0 := by
    linear_combination w * h.1 - u * h.2
  have hq : (u*z - v*w)*q = 0 := by
    linear_combination z * h.1 - v * h.2
  have h1 := loss 1 0 (by rw [(mul_eq_zero.mp hp).resolve_left rank]; ring)
  have h2 := loss 0 1 (by rw [(mul_eq_zero.mp hq).resolve_left rank]; ring)
  apply rank
  linear_combination z * h1.1 - w * h2.1

assert_no_sorry invisible
assert_no_sorry volume_test
assert_no_sorry measured
assert_no_sorry one_scalar

end ReciprocalSeam.MeasuredRank
