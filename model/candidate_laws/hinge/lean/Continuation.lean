import Mathlib.Tactic

/-! Fixed expected log likelihood without fixing all transition counts.
The two branch values include the current log likelihood and the
continuation. The mass of the aggregate group need not be fixed. -/

namespace Hinge.Continuation
set_option autoImplicit false

theorem pooled (p u v a b V : ℝ)
    (cost : V = p*a + (1-p)*b)
    (rule : u = (u+v)*p ∨ a = b) :
    u * (a - V) + v * (b - V) = 0 := by
  rw [cost]
  rcases rule with pos | eq
  · linear_combination (a-b) * pos
  · rw [eq]
    ring

theorem equal_children (x : ℝ) :
    Real.log (2 * (1/2 : ℝ)) + x = x := by norm_num

/-- Expected log density telescopes separately for each competitor.
V t denotes its expectation of the same continuation function at step t.
The group identities are summed at a step before applying this lemma. -/
theorem telescope (L V : ℕ → ℝ) (n : ℕ)
    (step : ∀ i < n, L i + V (i+1) - V i = 0) :
    (∑ i ∈ Finset.range n, L i) = V 0 - V n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih (fun i hi => step i (by omega))]
    have last := step n (by omega)
    linarith

theorem fixed (L M V W : ℕ → ℝ) (n : ℕ)
    (left : ∀ i < n, L i + V (i+1) - V i = 0)
    (right : ∀ i < n, M i + W (i+1) - W i = 0)
    (start : V 0 = W 0) (finish : V n = W n) :
    (∑ i ∈ Finset.range n, L i) = ∑ i ∈ Finset.range n, M i := by
  rw [telescope L V n left, telescope M W n right, start, finish]

#print axioms pooled
#print axioms equal_children
#print axioms fixed
end Hinge.Continuation
