import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Symmetric colours in a vacancy background. These scalar inequalities
use the support census, Gauss lower bounds and variational argument in NOTE. -/
namespace ReciprocalSeam.Mobility
set_option autoImplicit false

theorem trial :
    ((3/2)*(1-4/5)^2 + (3+33*(4/5)^2)/18) / (1+3*(4/5)^2) =
        (35/73 : ℝ) ∧ (35/73:ℝ) < 481/1000 := by norm_num

theorem path (x y : ℝ) :
    (77/200)*(x^2+y^2) ≤ (1/2+8/18)*x^2+(1/2+6/18)*y^2-x*y := by
  nlinarith [sq_nonneg ((559/500)*x-y), sq_nonneg x, sq_nonneg y]

theorem star (x y w : ℝ) (h : w^2 = 3) :
    (8/25)*(x^2+y^2) ≤ (3/2+3/18)*x^2+(1/2+7/18)*y^2-w*x*y := by
  nlinarith [sq_nonneg ((267/100)*x-w*y), congrArg (fun a : ℝ => a*y^2) h,
             sq_nonneg x, sq_nonneg y]

theorem outside (s p q z E : ℝ) (unit : s^2+p^2+q^2=1)
    (exit_bound : z^2 ≤ (3/2)*s^2+3*p^2)
    (energy : (51+8/25+1/3)*s^2+(51+77/200+1/3)*p^2+
              (64+1/6)*q^2-2*q*z ≤ E) :
    51+481/1000 ≤ E := by
  nlinarith [sq_nonneg ((13+1/6-481/1000)*q-z), sq_nonneg s, sq_nonneg p]

theorem connected (q : ℝ) (bound :
    ((13+1/6-35/73)*q)^2 ≤ 3*(1-q^2)) :
    9817/10000 < 1-q^2 := by nlinarith

assert_no_sorry trial
assert_no_sorry path
assert_no_sorry star
assert_no_sorry outside
assert_no_sorry connected
end ReciprocalSeam.Mobility
