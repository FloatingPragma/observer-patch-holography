import Mathlib.Tactic

namespace CapturedCharge

/-- Candidate rest energy if x and y are the translational stopping energies of
two freely recoiling products of opposite momentum, with reference rest energy r. -/
noncomputable def inferred (r x y : ℝ) : ℝ := (y / x) * r + (y ^ 2 - x ^ 2) / (2 * x)

/-- A common positive work gain and any dark-subtracted correction depending
only on the observed charge increment leave the upper/lower gap ratio at 3/2
when all four observed increments vanish. The lower gap is strictly positive. -/
theorem correctedGaps {Q : Type*} [Zero Q] (f : Q → ℝ) (dark : f 0 = 0)
    (a r : ℝ) (gain : 0 < a) (refMass : 0 ≤ r) :
    let h := a + f 0
    let l := 2 * a / 3 + f 0
    0 < r - inferred r h l ∧
      (inferred r l h - r) / (r - inferred r h l) = 3 / 2 := by
  dsimp only
  rw [dark]
  simp only [add_zero]
  have ha : a ≠ 0 := ne_of_gt gain
  have low : r - inferred r a (2 * a / 3) = r / 3 + 5 * a / 18 := by
    unfold inferred
    field_simp
    ring
  have high : inferred r (2 * a / 3) a - r = r / 2 + 5 * a / 12 := by
    unfold inferred
    field_simp
    ring
  rw [low, high]
  have gap : 0 < r / 3 + 5 * a / 18 := by linarith
  exact ⟨gap, (div_eq_iff (ne_of_gt gap)).2 (by ring)⟩

/-- An exactly additive conversion to real energy kills any charge of period three. -/
theorem periodicEnergy {Q : Type*} [AddCommMonoid Q] (energy : Q →+ ℝ)
    (q : Q) (period : 3 • q = 0) : energy q = 0 := by
  have h := congrArg energy period
  rw [map_nsmul, map_zero] at h
  simpa using h

end CapturedCharge
