import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.NativeCentreComposition

/-- The two-half commutator uses the same blocks and their adjoints.
Any phase it generates depends on the blocks failing to commute. -/
theorem commuting_half_word_returns {G : Type*} [Group G] (a b : G)
    (commute : a * b = b * a) : b⁻¹ * a⁻¹ * b * a = 1 := by
  rw [mul_assoc, mul_assoc, ← commute]
  simp [← mul_assoc]

/-- A cyclic address shift on a three-path Fourier label has an exact
cubic phase. This relation makes no assumption about routed material. -/
theorem cyclic_address_read (z : ℂ) (root : z ^ 3 = 1) :
    (z ^ 2, (1 : ℂ), z) = (z ^ 2 * 1, z ^ 2 * z, z ^ 2 * z ^ 2) := by
  have h₁ : z ^ 2 * z = 1 := by
    calc
      z ^ 2 * z = z ^ 3 := by ring
      _ = 1 := root
  have h₂ : z ^ 2 * z ^ 2 = z := by
    calc
      z ^ 2 * z ^ 2 = z ^ 3 * z := by ring
      _ = z := by simp [root]
  rw [h₁, h₂, mul_one]

/-- A supplied unit phase leaves the marginal work-bin weight exactly
unchanged, independently of the material in that bin. -/
theorem route_phase_preserves_work (phase wave : ℂ)
    (unit : Complex.normSq phase = 1) :
    Complex.normSq (phase * wave) = Complex.normSq wave := by
  rw [Complex.normSq_mul, unit, one_mul]

end OPH.MamenasVisser.NativeCentreComposition
