import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# An exact endpoint comparison and its finite precision counterpart

This is a conditional consequence for a particular proper-clock interpretation.
Neither the segment bound nor the possible physical placement of a contact
is a property of the address graph. The exact theorem uses the ideal instrument
probability law. The finite theorem takes a separate experimental bound as input.
-/

namespace UnisonRelay.Watch.Station

open Real

/-- The triplet completes a full cycle at the twelfth nominal turn. -/
theorem twelfth : cos (12*(π/6)) = 1 := by
  rw [show (12:ℝ)*(π/6) = 2*π by ring, cos_two_pi]

/-- An arbitrary initial phase is allowed. If the stay is at a crest, an
extra positive deficit of at most half a rotation cannot also be at a crest. -/
theorem crest {x δ : ℝ} (start : cos x = 1) (finish : cos (x-δ) = 1)
    (range : 0 ≤ δ ∧ δ ≤ π) : δ = 0 := by
  have s : sin x = 0 := by
    have u := sin_sq_add_cos_sq x
    rw [start] at u
    nlinarith
  rw [cos_sub, start, s, zero_mul, add_zero, one_mul] at finish
  exact injOn_cos range ⟨le_rfl, Real.pi_pos.le⟩ (finish.trans cos_zero.symm)

/-- Upper bound on both proper durations combined. For instance use
ReturnBound.combine at a+b=6. Clock agreement over the rest of the
trajectory and identification with proper duration are essential. -/
theorem exact_return {x τ ω d : ℝ} (nonneg : 0 ≤ τ) (positive : 0 < ω)
    (scale : 6*ω ≤ π) (budget : τ^2+4*d^2 ≤ 6^2)
    (stay : cos x = 1) (trip : cos (x-ω*(6-τ)) = 1) : d = 0 := by
  have bound : τ ≤ 6 := by nlinarith [sq_nonneg d]
  have h := crest stay trip
    ⟨mul_nonneg positive.le (by linarith), by nlinarith [mul_nonneg positive.le nonneg]⟩
  have restored : 6-τ = 0 := (mul_eq_zero.mp h).resolve_left positive.ne'
  rw [show τ = 6 by linarith] at budget
  nlinarith

/-- Conservative margins of the two termination scans. -/
theorem resolved {τ d : ℝ} (budget : τ^2+4*d^2 ≤ 6^2)
    (duration : 6 - 81/10000 ≤ τ) : |d| < 156/1000 := by
  have h := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 6 - 81/10000) duration 2
  apply abs_lt.mpr
  constructor <;> nlinarith

/-- Even the weaker 0.64 optical floor would require a lapse above
1.022 somewhere under the normalized segment bound. -/
theorem required_lapse {τ κ d : ℝ} (hk : 0 < κ)
    (budget : (τ/κ)^2+4*d^2 ≤ 6^2)
    (duration : 6 - 81/10000 ≤ τ) (floorD : 64/100 ≤ d) : 1022/1000 < κ := by
  by_contra! h
  have hi : 5862/1000 < τ/κ := (lt_div_iff₀ hk).mpr (by linarith)
  have h₁ := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 5862/1000) hi.le 2
  have h₂ := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 64/100) floorD 2
  linarith

assert_no_sorry twelfth
assert_no_sorry crest
assert_no_sorry exact_return
assert_no_sorry resolved
assert_no_sorry required_lapse

end UnisonRelay.Watch.Station
