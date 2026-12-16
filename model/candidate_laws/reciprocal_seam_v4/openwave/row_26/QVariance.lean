import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite entropy ceiling for an observable with three recorded letters.
The variance is obtained from pairs of independent copies. No geometric
identification of that variance is assumed. -/

namespace ReciprocalSeam.QVariance
open Real
noncomputable section

def h (p : ℝ) := -p * log p

private theorem letter (p a : ℝ) (hp : 0 ≤ p) :
    h p ≤ exp a - p - p*a := by
  rcases hp.eq_or_lt with rfl|hp
  · simp [h, exp_pos a |>.le]
  have e := exp_pos a
  have b := log_le_sub_one_of_pos (div_pos e hp)
  rw [log_div e.ne' hp.ne', log_exp] at b
  have c := mul_le_mul_of_nonneg_left b hp.le
  rw [mul_sub p (exp a / p) 1, mul_div_cancel₀ _ hp.ne'] at c
  unfold h
  linarith only [c]

private theorem mgf (b : ℝ) :
    exp (-2*log 2 + 2*b - b^2) + exp (-log 2 - b^2) +
    exp (-2*log 2 - 2*b - b^2) ≤ 1 := by
  have t : exp (2*b)/4 + 1/2 + exp (-(2*b))/4 = cosh b ^ 2 := by
    rw [cosh_eq, two_mul, neg_add, exp_add, exp_add]
    have z : exp b * exp (-b) = 1 := by rw [← exp_add, add_neg_cancel, exp_zero]
    linear_combination -z / 2
  have low := cosh_le_exp_half_sq b
  have up := pow_le_pow_left₀ (cosh_pos b).le low 2
  rw [sq (exp _), ← exp_add, show b^2/2+b^2/2=b^2 by ring] at up
  have n : exp (-2*log 2) = 1/4 := by
    rw [neg_mul, exp_neg, two_mul, exp_add, exp_log (by norm_num)]
    norm_num
  rw [exp_sub, exp_sub, exp_sub, sub_eq_add_neg (-2*log 2) (2*b),
      exp_add, exp_add, n, exp_neg (log 2), exp_log (by norm_num)]
  rw [← add_div, ← add_div, div_le_iff₀ (exp_pos _)]
  linarith only [t,up]

/-- x,y,z are probabilities of the positive, central and negative readings. -/
theorem ceiling (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (s : x+y+z=1) :
    h x + h y + h z - log 2 * (x+z-(x-z)^2) ≤ log 2 - (1-log 2)*(x-z)^2 := by
  let b := x-z
  have a := letter x (-2*log 2 + 2*b - b^2) hx
  have c := letter y (-log 2 - b^2) hy
  have e := letter z (-2*log 2 - 2*b - b^2) hz
  have u := mgf b
  have l := congrArg (fun r : ℝ => r*(log 2 + (x-z)^2 - 1)) s
  dsimp [b] at a c e u l
  linarith only [a,c,e,u,l]

theorem paired (x y z : ℝ) (s : x+y+z=1) :
    x*y+y*z+4*x*z = x+z-(x-z)^2 := by
  linear_combination (x+z)*s

/-- Every probability tangent to the reference has the same first moment
of squared differences as the first change of nonzero probability. -/
theorem tangent (a b t : ℝ) :
    (1/4+t*a)+(1/4+t*b)-((1/4+t*a)-(1/4+t*b))^2 =
      1/2+t*(a+b)-t^2*(a-b)^2 := by ring

assert_no_sorry paired
assert_no_sorry tangent
assert_no_sorry ceiling
end
end ReciprocalSeam.QVariance
