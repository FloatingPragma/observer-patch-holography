import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.ExtendedCyclicRecoil

/-- Matching standing and winding readings fix the full-period phase of both
    routes when their half-period clocks lie on the principal branch. -/
theorem same_principal_phase {first second g q : ℝ}
    (firstTrace : Real.cos (first / 2) = Real.cos (g / 2) * Real.cos (q / 2))
    (secondTrace : Real.cos (second / 2) = Real.cos (g / 2) * Real.cos (q / 2))
    (firstRange : first / 2 ∈ Set.Icc 0 Real.pi)
    (secondRange : second / 2 ∈ Set.Icc 0 Real.pi) :
    first = second := by
  have half := Real.strictAntiOn_cos.injOn firstRange secondRange
    (firstTrace.trans secondTrace.symm)
  linarith only [half]

/-- Once observers select the same signed line, the common phase gives the
    same recorded advance after any finite hold, including one and two periods. -/
theorem same_signed_hold {first second : ℝ} (same : first = second)
    (direction : ℝ) (periods : ℕ) :
    (periods : ℝ) * (direction * first) = (periods : ℝ) * (direction * second) := by
  rw [same]

/-- The centered five-site winding reader reports −2 for the +3 impulse.
    The ten-site reader reports +3 and can distinguish it from −2. -/
theorem third_winding_alias :
    ((3 : ℤ) + 2) % 5 - 2 = -2 ∧
    ((3 : ℤ) + 5) % 10 - 5 = 3 ∧
    (3 : ℤ) % 10 ≠ (-2) % 10 := by
  decide

end OPH.MamenasVisser.ExtendedCyclicRecoil
