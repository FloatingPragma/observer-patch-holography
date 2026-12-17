import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Fixed receivers, two local retarded tails and no common clock origin. -/
namespace ReciprocalSeamV4.DriftBlind

theorem pulse (t h a b : ℝ) :
    ((t-h)^2-a)*((t-h)^2-b) =
      t^4-4*h*t^3+(6*h^2-a-b)*t^2+(2*h*(a+b)-4*h^3)*t+
        (h^2-a)*(h^2-b) := by ring

/-- Delays may coincide. Only the leading three coefficients are needed. -/
theorem inverse {g h a b l m n : ℝ} (hg : 0 < g)
    (four : l = g) (three : m = -4*g*h) (two : n = g*(6*h^2-a-b)) :
    -m/(4*l)=h ∧ 6*h^2-n/l=a+b := by
  subst l
  rw [three,two]
  have e : g * (6*h^2-a-b) / g = 6*h^2-a-b := by
    rw [div_eq_iff (ne_of_gt hg)]
    ring
  rw [e]
  exact ⟨(div_eq_iff (ne_of_gt (show 0 < 4*g by linarith))).2 (by ring),by ring⟩

/-- After all sums between known sites are removed, any remaining
sum with an unrecovered end bounds the smallest new radius from above.
The home and that end realize equality. -/
theorem next {a b d : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (fresh : d ≤ a ∨ d ≤ b) : 0+d ≤ a+b := by
  rcases fresh with left | right <;> linarith

/-- In the ten pair-sum table, the column of one local aperture is
obtained by subtracting a quarter of the total from its four hits. -/
theorem column (a b c d e : ℝ) :
    (a+b)+(a+c)+(a+d)+(a+e) -
      ((a+b)+(a+c)+(a+d)+(a+e)+(b+c)+(b+d)+(b+e)+(c+d)+(c+e)+(d+e))/4 =
      3*a := by ring

/-- Reciprocity fixes a clock ratio in square units. -/
theorem rate {u v r a b : ℝ} (nonzero : a ≠ 0)
    (left : a = u*r) (right : b = v*r) : b*u/a=v := by
  apply (div_eq_iff nonzero).2
  rw [left,right]
  ring

assert_no_sorry pulse
assert_no_sorry inverse
assert_no_sorry next
assert_no_sorry column
assert_no_sorry rate
end ReciprocalSeamV4.DriftBlind
