import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

set_option autoImplicit false
namespace ReciprocalSeam.ReturnThreshold

/-- If Hx_i / x_i is enclosed and w_i = g_i G_ii x_i for a positive
lowest vector g, then the weighted mean encloses the lowest energy. -/
theorem ratio_bounds {n : ℕ} (w r : Fin n → ℝ) (l e u : ℝ)
    (hw : ∀ i, 0 ≤ w i) (total : 0 < ∑ i, w i)
    (measure : ∑ i, w i * r i = (∑ i, w i) * e)
    (enclosed : ∀ i, l ≤ r i ∧ r i ≤ u) : l ≤ e ∧ e ≤ u := by
  have h : (∑ i, w i) * l ≤ (∑ i, w i) * e := by
    rw [← measure, Finset.sum_mul]
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (enclosed i).1 (hw i)
  have k : (∑ i, w i) * e ≤ (∑ i, w i) * u := by
    rw [← measure, Finset.sum_mul]
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (enclosed i).2 (hw i)
  exact ⟨le_of_mul_le_mul_left h total, le_of_mul_le_mul_left k total⟩

/-- Minimize A+X+tD at each t. The three inequalities are trial
comparisons of the minimizer at 1, t and 1 respectively. -/
theorem aperture (t n a x d e f g : ℝ)
    (left : 0 ≤ t) (right : t ≤ 1)
    (at_t : a+x+t*d ≤ e-(1-t)*f)
    (at_one : e ≤ a+x+d)
    (at_higher : g ≤ e+f/54) (same : t = 1 → f = d)
    (p1 : e ≤ 2.52224051) (p2 : 2.54069221 ≤ g)
    (cross : 5/18 ≤ x) (neutral : 1.60297366 ≤ n) :
    0.35490272 ≤ n-a := by
  have slope : 0.99639180 ≤ f := by linarith
  by_cases h : t = 1
  · subst t
    simp only [sub_self, zero_mul, sub_zero, one_mul] at at_t
    linarith [same rfl]
  · have hd : f ≤ d := by
      by_contra! hl
      nlinarith only [at_t, at_one, mul_pos (sub_pos.mpr (lt_of_le_of_ne right h))
        (sub_pos.mpr hl)]
    nlinarith only [p1, at_t, mul_le_mul_of_nonneg_left hd left, slope, cross, neutral]

theorem balance (n p u l c : ℝ) :
    (n+2*l+u+u) - (p+l+2*u+l+c) = n-p-c := by ring

/-- The operational comparison is invariant under opposed shifts of
the target and exterior assignments. -/
theorem reassign (a b shift : ℝ) :
    (a+shift)-(b+shift) = a-b := by ring

theorem ordering (a b q : ℝ) (budget : q = a-b)
    (measured : 0.07818466 ≤ q) (outside : 0 ≤ b) : 0 < a := by linarith

theorem after_leg (q : ℝ) (measured : q ≤ 0.07818470) :
    q-9/18 ≤ -0.42181530 := by linarith

end ReciprocalSeam.ReturnThreshold
