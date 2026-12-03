import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-! A positive free shell is the Euclidean norm of the vector (R,c p).
Adding opposite spatial impulses changes its last coordinates by opposite
vectors and leaves R fixed. A common reference offset cancels. -/

namespace OPH.OpposedRecoil

variable {V : Type*} [SeminormedAddCommGroup V] [NormedSpace ℝ V]

theorem opposed_work_nonnegative (x d : V) (offset : ℝ) :
    0 ≤ ((‖x + d‖ + offset) + (‖x - d‖ + offset))/2 - (‖x‖ + offset) := by
  have bound : 2 * ‖x‖ ≤ ‖x + d‖ + ‖x - d‖ := by
    calc
      2 * ‖x‖ = ‖(2 : ℝ) • x‖ := by rw [norm_smul]; norm_num
      _ = ‖(x + d) + (x - d)‖ := by rw [two_smul]; congr 1; abel
      _ ≤ _ := norm_add_le _ _
  linarith

/-- Independently prepared replicas can have a broad incoming momentum
distribution. Averaging with its Born weights preserves the lower bound. -/
theorem packet_opposed_work_nonnegative {ι : Type*} (s : Finset ι) (w : ι → ℝ)
    (x d : ι → V) (offset : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    0 ≤ ∑ i ∈ s, w i * (((‖x i + d i‖ + offset) + (‖x i - d i‖ + offset))/2 -
      (‖x i‖ + offset)) := by
  exact Finset.sum_nonneg (fun i hi =>
    mul_nonneg (hw i hi) (opposed_work_nonnegative (x i) (d i) offset))

end OPH.OpposedRecoil
