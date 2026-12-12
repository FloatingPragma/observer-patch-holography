import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One uniqueness lemma for minimum electric fields and the signed clock comparison. -/
namespace OPH.ReciprocalSeam.GradientClock
open Finset

/-- A gradient with vanishing divergence is zero. Apply to the difference
of the weighted sum of minima and the gradient of the local potential. -/
theorem unique {V E : Type} [Fintype V] [Fintype E]
    (D : V → E → ℝ) (p : V → ℝ) (u v : E → ℝ)
    (hg : ∀ e, u e - v e = ∑ x, p x * D x e)
    (hd : ∀ x, ∑ e, D x e * (u e - v e) = 0) :
    u = v := by
  have hn : ∑ e, (u e - v e)^2 = 0 := by
    calc
      _ = ∑ e, ∑ x, p x * (D x e * (u e - v e)) := by
        apply sum_congr rfl
        intro e _
        simp only [← mul_assoc, ← sum_mul, ← hg, pow_two]
      _ = ∑ x, p x * ∑ e, D x e * (u e - v e) := by
        rw [sum_comm]
        simp only [mul_sum]
      _ = 0 := by simp [hd]
  funext e
  have h := (sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (u i - v i))).mp hn e (mem_univ _)
  exact sub_eq_zero.mp (sq_eq_zero_iff.mp h)

/-- A common phase and any common electric zero cancel. A change of
elapsed action scales the comparison. No common clock origin is needed. -/
theorem elapsed {I : Type} [Fintype I] (w a : I → ℝ)
    (n s offset common : ℝ) (hw : ∑ i, w i = 0)
    (ha : ∑ i, w i * a i = 1) :
    ∑ i, w i * (common + n*s*(a i+offset)) = n*s := by
  calc
    _ = ∑ i, ((common+n*s*offset)*w i + n*s*(w i*a i)) := by
      apply sum_congr rfl
      intros
      ring
    _ = n*s := by rw [sum_add_distrib, ← mul_sum, ← mul_sum, hw, ha]; ring

assert_no_sorry unique
assert_no_sorry elapsed
end OPH.ReciprocalSeam.GradientClock
