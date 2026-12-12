import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.BigOperators.Ring.Finset

namespace ReciprocalSeam.UniformSource

/-- In one word, a,b,c are the locations of the three weak stocks with a
the minority. The six others are the respective colour locations. A swap
can preserve all fixed counts of a split only within one part. -/
def inside (p q : Bool) : ℕ := if p = q then 1 else 0

theorem split_degree (a b c d e f g h i : Bool)
    (proper : ¬(a = b ∧ a = c ∧ a = d ∧ a = e ∧ a = f ∧ a = g ∧ a = h ∧ a = i)) :
    inside a b + inside a c + inside a d + inside a e +
    inside b f + inside b g + inside c h + inside c i ≤ 7 := by
  unfold inside
  grind

/-- Independence of counts a,b on the two fragments and a constant
total force a constant count in each. Apply to each region's weak count
and then to the total number of minority labels. -/
theorem fixed_counts (a b a' b' k : ℕ)
    (s : a + b = k) (t : a' + b' = k) (mix : a + b' = k) :
    a = a' ∧ b = b' := by omega

/-- One directed output is bounded by Cauchy followed by AM-GM. -/
theorem pointer_bound {x y r : ℝ} (h : r*r ≤ x*y) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    2*r ≤ x+y := by
  nlinarith [sq_nonneg (x-y)]

/-- A directed contact is one resolved word together with its partner.
The reverse contact contributes its own resolved output. -/
theorem directed_sum {V : Type} [Fintype V]
    (p : V → ℝ) (m r : V → V → ℝ)
    (prob : ∀ x, 0 ≤ p x) (total : ∑ x, p x = 1)
    (degree : ∀ x, ∑ y, m x y ≤ 7)
    (cap : ∀ x y, 2*r x y ≤ m x y * p x + m y x * p y) :
    ∑ x, ∑ y, r x y ≤ 7 := by
  have first : ∑ x, ∑ y, m x y * p x ≤ 7 := by
    calc
      _ ≤ ∑ x, 7 * p x := by
        refine Finset.sum_le_sum (fun x _ => ?_)
        rw [← Finset.sum_mul]
        exact mul_le_mul_of_nonneg_right (degree x) (prob x)
      _ = 7 := by rw [← Finset.mul_sum, total, mul_one]
  have second : ∑ x, ∑ y, m y x * p y ≤ 7 := by
    rw [Finset.sum_comm]
    exact first
  have bound := Finset.sum_le_sum (s := Finset.univ) fun x _ =>
    Finset.sum_le_sum (s := Finset.univ) fun y _ => cap x y
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum] at bound
  linarith

/-- Each fragment component may use a different split. Lengths of the
two-quadrature vectors in a mixture obey the triangle inequality. -/
theorem mixture {J : Type} [Fintype J] (w r : J → ℝ) (s : ℝ)
    (prob : ∀ j, 0 ≤ w j) (total : ∑ j, w j = 1)
    (bound : ∀ j, r j ≤ 7) (convex : s ≤ ∑ j, w j * r j) : s ≤ 7 := by
  calc
    _ ≤ ∑ j, w j * r j := convex
    _ ≤ ∑ j, w j * 7 := Finset.sum_le_sum fun j _ =>
      mul_le_mul_of_nonneg_left (bound j) (prob j)
    _ = 7 := by rw [← Finset.sum_mul, total, one_mul]

end ReciprocalSeam.UniformSource
