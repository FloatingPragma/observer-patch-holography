import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! First and last neutral ranks, fixed diagonal. The unknown complex coherence
lies in a disk. The terminal response coefficients come from the tested guide.
These implications neither determine those coefficients nor assume a rest energy. -/

namespace ReciprocalSeam.ReleasedOrder

/-- After subtracting the diagonal, the two local frequencies determine the
response of any terminal instrument. The determinant is measured separately. -/
theorem two_early_rates (a b c d x y u v C L : ℝ)
    (basis : a*d-b*c ≠ 0) (charge : C = a*x+b*y) (lower : L = c*x+d*y) :
    u*x+v*y = ((u*d-v*c)*C+(v*a-u*b)*L)/(a*d-b*c) := by
  rw [eq_div_iff basis, charge, lower]
  ring

/-- An orthogonal perturbation preserves one comparison and changes the
delayed one unless the two response vectors are parallel. -/
theorem one_mean_misses (a b u v t : ℝ)
    (ht : t ≠ 0) (indep : a*v-b*u ≠ 0) :
    a*(-b*t)+b*(a*t) = 0 ∧ u*(-b*t)+v*(a*t) ≠ 0 := by
  constructor
  · ring
  · rw [show u*(-b*t)+v*(a*t) = (a*v-b*u)*t by ring]
    exact mul_ne_zero indep ht

/-- Price residual for equal populations and arbitrary allowed coherence. -/
theorem disk (x y u v r : ℝ) (h : x^2+y^2 ≤ 1)
    (hr : 0 ≤ r) (size : u^2+v^2 ≤ r^2) :
    |u*x+v*y| ≤ r := by
  have bound : (u*x+v*y)^2 ≤ r^2 := by
    have s := mul_le_mul_of_nonneg_left h (add_nonneg (sq_nonneg u) (sq_nonneg v))
    nlinarith only [s, size, sq_nonneg (u*y-v*x)]
  rw [abs_le]
  constructor <;> nlinarith

/-- One signed end reading with error e. The interval is uniform on the disk. -/
theorem forecast (gap F observed β base x y u v r e : ℝ)
    (idn : gap+β*F = base+u*x+v*y)
    (population : x^2+y^2 ≤ 1) (hr : 0 ≤ r) (size : u^2+v^2 ≤ r^2)
    (gain : 0 ≤ β) (measured : |observed-F| ≤ e) :
    |gap-(base-β*observed)| ≤ r+β*e := by
  rw [abs_le] at measured ⊢
  obtain ⟨lo, hi⟩ := abs_le.mp (disk x y u v r population hr size)
  constructor
  · linarith [mul_le_mul_of_nonneg_left measured.1 gain]
  · linarith [mul_le_mul_of_nonneg_left measured.2 gain]

assert_no_sorry two_early_rates
assert_no_sorry one_mean_misses
assert_no_sorry disk
assert_no_sorry forecast

end ReciprocalSeam.ReleasedOrder
