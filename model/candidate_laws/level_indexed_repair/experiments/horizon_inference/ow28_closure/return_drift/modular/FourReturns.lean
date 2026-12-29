import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

namespace ModularReturns

noncomputable def quad (U V W x : ℝ) : ℝ := U + V*x + W*x^2

/-- Comparing a projective return with a fixed positive multiplicative change
of z reduces to the sign of a quadratic on a branch of fixed denominator sign. -/
theorem gap (A B C D k z : ℝ) (hz : z ≠ 0) (hd : C + D*z ≠ 0) :
    (A+B*z)/(C+D*z)/z - k =
      quad A (B-k*C) (-k*D) z / ((C+D*z)*z) := by
  rw [div_div, eq_div_iff (mul_ne_zero hd hz), sub_mul,
      div_mul_cancel₀ _ (mul_ne_zero hd hz)]
  unfold quad
  ring

/-- Four strictly increasing arguments of any quadratic cannot give +,-,+,-.
Apply the same statement to its negative for the opposite orientation. -/
theorem no_four (U V W x a b c : ℝ) (ha : 0<a) (hb : 0<b) (hc : 0<c)
    (p0 : 0 < quad U V W x) (p1 : quad U V W (x+a) < 0)
    (p2 : 0 < quad U V W (x+a+b)) (p3 : quad U V W (x+a+b+c) < 0) : False := by
  have ident :
      (b*c*(b+c))*quad U V W x +
        (a*(b+c)*(a+b+c))*quad U V W (x+a+b) =
      (c*(a+b)*(a+b+c))*quad U V W (x+a) +
        (a*b*(a+b))*quad U V W (x+a+b+c) := by
    unfold quad
    ring
  have lhs := add_pos (mul_pos (by positivity : 0 < b*c*(b+c)) p0)
                      (mul_pos (by positivity : 0 < a*(b+c)*(a+b+c)) p2)
  have rhs := add_neg (mul_neg_of_pos_of_neg (by positivity : 0 < c*(a+b)*(a+b+c)) p1)
                      (mul_neg_of_pos_of_neg (by positivity : 0 < a*b*(a+b)) p3)
  rw [← ident] at rhs
  exact (not_lt_of_gt lhs) rhs

assert_no_sorry gap
assert_no_sorry no_four

end ModularReturns
