import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace ReciprocalSeam.SingletBand

/-- On the orthogonal complement of the single low compact trial,
the compact and disconnected bounds dominate the two cross terms. -/
theorem isolation (x y a d b : ℝ)
    (compact : 18.90*x^2 ≤ a) (apart : 32*y^2 ≤ d) (cross : -(x*y) ≤ b) :
    18.81*(x^2+y^2) ≤ a+2*b+d := by
  nlinarith only [compact, apart, cross, sq_nonneg (x-12*y), sq_nonneg x, sq_nonneg y]

/-- Positive square-root mass shell with a common conversion cannot
give less gain at twice the momentum. The zero cancels. -/
theorem increasing (x y A B : ℝ)
    (hx : 0 < x) (hy : 0 < y) (ha : 0 ≤ A) (hb : 0 < B)
    (first : 1 = A*x^2 + B*x) (second : 4 = A*y^2 + B*y) : x < y := by
  by_contra! h
  have hsq : y^2 ≤ x^2 := by nlinarith
  nlinarith only [first, second, mul_le_mul_of_nonneg_left hsq ha,
    mul_le_mul_of_nonneg_left h hb.le]

/-- Two settings of the same terminal analyser determine a signed overlap. -/
theorem difference (a b c d : ℝ) :
    ((a+c)^2 + (b+d)^2) - ((a-c)^2 + (b-d)^2) = 4*(a*c+b*d) := by
  ring

end ReciprocalSeam.SingletBand
