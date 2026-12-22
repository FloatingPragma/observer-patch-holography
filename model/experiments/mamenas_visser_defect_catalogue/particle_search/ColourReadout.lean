import Mathlib.Tactic

namespace OPH.MamenasVisser.ColourReadout

/-- Entrywise sum of the equal-tag effects in the four qutrit bases. Summing
    the two ternary characters gives the second indicator on the left.
    Coincident entries on the right are the identity and swap matrices. -/
theorem four_basis_equal_tags : ∀ x u y v : Fin 3,
    (if x = u ∧ u = y ∧ y = v then 1 else 0) +
      (if x + u = y + v ∧ x*x + u*u = y*y + v*v then 1 else 0) =
    (if x = y ∧ u = v then 1 else 0) + (if x = v ∧ u = y then 1 else 0 : ℕ) := by
  decide

/-- The sum of the three swap effects is three times the symmetric
    projector minus three times the antisymmetric projector. Each swap
    expectation is the sum of its four equal-tag probabilities minus one. -/
theorem determinant_lower_from_tags (symmetric determinant equalSum : ℝ)
    (positive : 0 ≤ symmetric)
    (matched : 3 * (symmetric - determinant) = equalSum - 3) :
    1 - equalSum / 3 ≤ determinant := by linarith

/-- Two orthogonal detector templates cannot both have majority weight. -/
theorem unique_majority (first second : ℝ) (exclusive : first + second ≤ 1)
    (accepted : 1/2 < first) : second < 1/2 := by linarith

end OPH.MamenasVisser.ColourReadout
