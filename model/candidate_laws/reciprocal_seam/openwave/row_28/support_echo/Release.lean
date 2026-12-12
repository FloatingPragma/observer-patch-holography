import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace SupportEcho

/-- u=exp(Ka), v=exp(Kb) for a positive launch and return.
The optical equation is cleared of its common exponential denominator. -/
theorem echo {u v s : ℝ}
    (ray : 2*(v-u) = 2*s*((u*v+1)-(u+v))) :
    v-u = s*(u-1)*(v-1) := by linear_combination ray/2

theorem schedule {x s : ℝ} (hx : 1 < x)
    (first : x^4-x^3 = s*(x^3-1)*(x^4-1))
    (second : x^9-x^5 = s*(x^5-1)*(x^9-1)) :
    x^5 = x+1 := by
  have ha : 0 < x-1 := by linarith
  have hb : 0 < x^5+x^4-1 := by
    have h₁ : 1 < x^4 := one_lt_pow₀ hx (by decide)
    have h₂ : 0 < x^5 := by positivity
    linarith
  have hp : 0 < x^3*(x-1)^3*(x^2+x+1)*(x^5+x^4-1) := by positivity
  apply mul_left_cancel₀ hp.ne'
  linear_combination (x^5-1)*(x^9-1)*first - (x^3-1)*(x^4-1)*second

theorem ordered {x y : ℝ} (hx : 1 < x) (hy : x < y)
    (a : x^5 = x+1) (b : y^5 = y+1) : False := by
  have h₁ : 1 < x^4 := one_lt_pow₀ hx (by decide)
  have h₂ : 0 < (y-x)*(x^4-1 + y*x^3 + y^2*x^2 + y^3*x + y^4) := by
    have h : 0 < x^4-1 := by linarith
    have hh : 0 < y := by linarith
    have hxy : 0 < y-x := by linarith
    have hxx : 0 < x := by linarith
    exact mul_pos hxy (add_pos (add_pos (add_pos (add_pos h (by positivity))
       (by positivity)) (by positivity)) (by positivity))
  have h₃ : (y-x)*(x^4-1 + y*x^3 + y^2*x^2 + y^3*x + y^4) = 0 := by
    linear_combination b - a
  exact h₂.ne' h₃

theorem unique {x y : ℝ} (hx : 1 < x) (hy : 1 < y)
    (a : x^5 = x+1) (b : y^5 = y+1) : x = y := by
  rcases lt_trichotomy x y with h|h|h
  · exact (ordered hx h a b).elim
  · exact h
  · exact (ordered hy h b a).elim

assert_no_sorry echo
assert_no_sorry schedule
assert_no_sorry ordered
assert_no_sorry unique

end SupportEcho
