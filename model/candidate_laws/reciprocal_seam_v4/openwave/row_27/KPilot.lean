import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite signs for the pulse comparison. The elapsed-time interpretation
and the map to a positive impulse profile are separate hypotheses. -/

namespace ReciprocalSeam.KPilot
noncomputable section

theorem third {x : ℝ} (h : x ≤ 1) :
    0 ≤ x^2 - 3*x^3 + 3*x^4 - x^5 := by
  rw [show x^2 - 3*x^3 + 3*x^4 - x^5 = x^2*(1-x)^3 by ring]
  exact mul_nonneg (sq_nonneg _) (pow_nonneg (sub_nonneg.mpr h) _)

/-- Average the pairwise envelope with the same normalized weights on the
two copies. The first two moments are m,s. This includes mixed faces. -/
theorem short {m s : ℝ} (supp : s ≤ 9*m) :
    33*(2*s-2*m*m)-1460 ≤ -247/2 := by
  nlinarith [sq_nonneg (2*m-9)]

/-- Every term of the positive measure gives a square. -/
theorem gram {ι : Type*} (p : Finset ι) (v f : ι → ℝ) :
    0 ≤ ∑ i ∈ p, ∑ j ∈ p, v i * v j * (f i * f j) := by
  have a := sq_nonneg (∑ i ∈ p, v i * f i)
  rw [pow_two, Finset.sum_mul] at a
  simp_rw [Finset.mul_sum] at a
  simpa only [mul_mul_mul_comm (v _) (f _) (v _) (f _)] using a

def form (a b c d e g x y z : ℝ) :=
  a*x*x + d*y*y + g*z*z + 2*(b*x*y+c*x*z+e*y*z)

/-- Sum of squares for either of the two rounded matrices minus 490 I. -/
theorem positive {a b c d e g : ℝ} (ha : 0 < a) (hm : 0 < a*d-b^2)
    (ht : 0 < a*d*g + 2*b*c*e - a*e^2 - d*c^2 - g*b^2) (x y z : ℝ) :
    0 ≤ form a b c d e g x y z := by
  have h : a*(a*d-b^2)*form a b c d e g x y z =
      (a*d-b^2)*(a*x+b*y+c*z)^2 + ((a*d-b^2)*y+(a*e-b*c)*z)^2 +
      a*(a*d*g+2*b*c*e-a*e^2-d*c^2-g*b^2)*z^2 := by
    unfold form
    ring
  apply nonneg_of_mul_nonneg_right _ (mul_pos ha hm)
  rw [h]
  exact add_nonneg (add_nonneg (mul_nonneg hm.le (sq_nonneg _)) (sq_nonneg _))
    (mul_nonneg (mul_pos ha ht).le (sq_nonneg _))

theorem plus (x y z : ℝ) :
    0 ≤ form 67243 26236 30541 26241 1690 21029 x y z :=
  positive (by norm_num) (by norm_num) (by norm_num) x y z

theorem minus (x y z : ℝ) :
    0 ≤ form 4797 5402 4441 6790 4950 4133 x y z :=
  positive (by norm_num) (by norm_num) (by norm_num) x y z

assert_no_sorry third
assert_no_sorry short
assert_no_sorry gram
assert_no_sorry positive
assert_no_sorry plus
assert_no_sorry minus

end
end ReciprocalSeam.KPilot
