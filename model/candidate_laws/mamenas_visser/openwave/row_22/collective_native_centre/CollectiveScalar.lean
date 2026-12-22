import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.CollectiveScalar

/-- On a tensor branch, the two endpoint eigenvalues multiply. -/
theorem product_of_line_reads (z w a b : ℂ) :
    (z * a) * (w * b) = (z * w) * (a * b) := by
  ring

/-- A collective code with one circular line and one fixed axis has a
scalar action exactly when both logical branches carry that scalar. -/
theorem scalar_on_both_limbs (moved home target : ℂ) :
    (∀ a b : ℂ, (moved * a, home * b) = (target * a, target * b)) ↔
      moved = target ∧ home = target := by
  constructor
  · intro h
    constructor
    · simpa using congrArg Prod.fst (h 1 0)
    · simpa using congrArg Prod.snd (h 0 1)
  · rintro ⟨rfl, rfl⟩ a b
    rfl

/-- The two orthogonal output limbs contribute separately to the
unwanted port when comparing the whole code against a supplied scalar. -/
theorem target_port_residue (moved home target a b : ℂ) :
    Complex.normSq (target * a - moved * a) +
      Complex.normSq (target * b - home * b) =
      Complex.normSq (target - moved) * Complex.normSq a +
      Complex.normSq (target - home) * Complex.normSq b := by
  simp only [← sub_mul, Complex.normSq_mul]

end OPH.MamenasVisser.CollectiveScalar
