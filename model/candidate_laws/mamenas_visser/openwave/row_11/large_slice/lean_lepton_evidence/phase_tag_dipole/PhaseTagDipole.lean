import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.PhaseTagDipole

/-- The finite outgoing-minus-incoming charge flux is the initial
excess minus the measured terminal excess. -/
theorem sum_local_balance (occupancy divergence : ℕ → ℝ)
    (h : ∀ t, divergence t = occupancy t - occupancy (t + 1)) (ages : ℕ) :
    ∑ t ∈ Finset.range ages, divergence t = occupancy 0 - occupancy ages := by
  induction ages with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih, h]; ring

/-- If the continuation's recorded sign is independent of the accepted
orbital label at fixed charge word, the contrast normalizes to the same
current reading in each label. -/
theorem conditional_sign_difference (p r dark darkRef : ℝ) (hp : p ≠ 0) (hr : r ≠ 0) :
    (p * dark - p * darkRef) / p = (r * dark - r * darkRef) / r := by
  rw [← mul_sub, ← mul_sub, mul_comm p, mul_comm r, mul_div_cancel_right₀ _ hp,
    mul_div_cancel_right₀ _ hr]

end OPH.MamenasVisser.PhaseTagDipole
