import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Paired differences at a fixed background, with one common modal
response. D u is the injection of a measured gain change u. The
detector in direction v pairs against D v in the same coordinates.
Reciprocity alone requires neither linearity of D nor an isometry.
Using the diagonal bounds on measured norms requires an isometry.
-/

namespace Thread.Impulse
noncomputable section

variable {I U : Type*} [Fintype I] (a : I → ℝ) (D : U → I → ℝ)

def M (u v : U) := ∑ i, a i * D u i * D v i

def readout (v : U) (signal : I → ℝ) := ∑ i, D v i * signal i

/-- X,H denote differences on the kick write, X',H' differences
on the next. The restoration rule is an oscillator hypothesis. -/
theorem compression (u v : U) (X H X' H' : I → ℝ)
    (commonX : ∀ i, X i = 0) (commonH : ∀ i, H i = 0)
    (kick : ∀ i, X' i = X i + D u i + H i)
    (restore : ∀ i, H' i = H i - a i * X' i) :
    X' = D u ∧ -readout D v H' = M a D u v := by
  have hx : X' = D u := by
    funext i
    simp [kick, commonX, commonH]
  refine ⟨hx, ?_⟩
  unfold readout M
  rw [← Finset.sum_neg_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [restore, commonH, hx]
  ring

theorem reciprocal (u v : U) : M a D u v = M a D v u := by
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- For linear D this identity and reciprocity give bilinearity. -/
theorem combine (u v w z : U) (b c : ℝ)
    (linear : ∀ i, D w i = b * D u i + c * D v i) :
    M a D w z = b * M a D u z + c * M a D v z := by
  unfold M
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [linear]
  ring

theorem nonnegative (u : U) (lo : ∀ i, 0 ≤ a i) : 0 ≤ M a D u u := by
  apply Finset.sum_nonneg
  intro i _
  rw [mul_assoc, ← sq]
  exact mul_nonneg (lo i) (sq_nonneg _)

theorem upper (u : U) (hi : ∀ i, a i ≤ 4) :
    M a D u u ≤ 4 * ∑ i, (D u i)^2 := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [mul_assoc, ← sq]
  exact mul_le_mul_of_nonneg_right (hi i) (sq_nonneg _)

/-- If r is the adjoint response, testing it against itself gives
M(u,r) = ‖r‖². The displayed premise also uses ‖Dr‖² = ‖r‖². -/
theorem normBound (u r : U) (stable : ∀ i, 0 ≤ a i ∧ a i ≤ 4)
    (matched : M a D u r = ∑ i, (D r i)^2) :
    (∑ i, (D r i)^2) ≤ 4 * M a D u u := by
  have h : 2 * M a D u r - (∑ i, (D r i)^2) ≤ 4 * M a D u u := by
    unfold M
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    nlinarith only [sq_nonneg (a i * D u i - D r i),
      mul_nonneg (mul_nonneg (stable i).1 (sub_nonneg.mpr (stable i).2)) (sq_nonneg (D u i))]
  rw [matched] at h
  linarith

theorem discrepancy (u v : U) (p q ε δ : ℝ)
    (forward : |p - M a D u v| ≤ ε) (backward : |q - M a D v u| ≤ δ) :
    |p - q| ≤ ε + δ := by
  rw [reciprocal a D v u, abs_sub_comm] at backward
  exact (abs_sub_le p (M a D u v) q).trans (add_le_add forward backward)

assert_no_sorry compression
assert_no_sorry reciprocal
assert_no_sorry combine
assert_no_sorry nonnegative
assert_no_sorry upper
assert_no_sorry normBound
assert_no_sorry discrepancy

end
end Thread.Impulse
