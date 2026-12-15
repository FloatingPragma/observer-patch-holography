import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three nested clock deadlines. The optical interpretation, smoothness
and angular sampling are separate hypotheses in three_deadlines.md. -/

namespace ReciprocalSeam.ThreeDeadlines

def score (a b c : ℝ) := (b-a)^2 - a*c

/-- The two nuisance gains never generate this reading on the reference. -/
theorem reference (A k : ℝ) :
    score A (k*A) ((k-1)^2*A) = 0 := by
  unfold score
  ring

/-- The unnormalized derivative, given fractional changes of the three rates. -/
theorem slope (A k x y z : ℝ) :
    2*(k*A-A)*(k*A*y-A*x) - (A*x)*((k-1)^2*A) - A*((k-1)^2*A*z) =
    A^2*(k-1)*(2*k*y-(k+1)*x-(k-1)*z) := by ring

theorem detect {A k x y z : ℝ} (h : 0 < A) (hk : 4 ≤ k)
    (hresponse : (k+1)*x+(k-1)*z < 2*k*y) :
    0 < A^2*(k-1)*(2*k*y-(k+1)*x-(k-1)*z) := by
  exact mul_pos (mul_pos (sq_pos_of_pos h) (by linarith)) (by linarith)

/-- One descent step once a constant and the clock tangent have been removed.
x,y,z denote the remainders divided by the fourth power at each span. -/
theorem contract {k x y z M : ℝ} (hk : 4 ≤ k) (hm : 0 ≤ M) (hx : |x| ≤ M)
    (hy : |y| ≤ M) (h : 81*(k-1)*z = 32*k*y-(k+1)*x) :
    |z| ≤ (133/243:ℝ)*M := by
  have a : 81*(k-1) > 0 := by linarith
  have b : 0 < k+1 := by linarith
  have c : 0 < 32*k := by linarith
  apply le_of_mul_le_mul_left _ a
  rw [← abs_of_pos a, ← abs_mul, abs_of_pos a, h]
  refine le_trans (abs_sub _ _) ?_
  rw [abs_mul (32*k) y,abs_mul (k+1) x,abs_of_pos b,abs_of_pos c]
  nlinarith [mul_le_mul_of_nonneg_left hx b.le, mul_le_mul_of_nonneg_left hy c.le,
    mul_nonneg (sub_nonneg.mpr hk) hm]

theorem rigidity {M : ℝ} (hm : 0 ≤ M) (h : M ≤ (133/243:ℝ)*M) : M = 0 := by
  linarith

assert_no_sorry reference
assert_no_sorry slope
assert_no_sorry detect
assert_no_sorry contract
assert_no_sorry rigidity

end ReciprocalSeam.ThreeDeadlines
