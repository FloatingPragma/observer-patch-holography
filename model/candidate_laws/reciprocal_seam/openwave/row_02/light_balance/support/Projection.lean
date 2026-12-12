import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-! Finite real seam vectors. Each seam occurs once in the Euclidean dot product.
Divide each squared norm by 36 for the calibrated electric work. -/

open scoped Matrix

namespace ReciprocalSeam.Row02.LightBalance

variable {S V : Type*} [Fintype S] [Fintype V] {E U W R : S → ℝ}

/-- The stationary blank U removes the residual circulation R from the assembled kick. -/
theorem stationary_difference (blank : U = E + W - R) (orth : U ⬝ᵥ R = 0) :
    E ⬝ᵥ E - U ⬝ᵥ U = -((E + W) ⬝ᵥ (E + W) - E ⬝ᵥ E) + R ⬝ᵥ R := by
  have split : E + W = U + R := by rw [blank, sub_add_cancel]
  rw [split, add_dotProduct, dotProduct_add, dotProduct_add, dotProduct_comm R U, orth]
  ring

/-- Summing the probed circulation against the signed kicks recovers its squared norm. -/
theorem probe_correction (orth : (W - R) ⬝ᵥ R = 0) : W ⬝ᵥ R = R ⬝ᵥ R := by
  rwa [sub_dotProduct, sub_eq_zero] at orth

/-- A potential gradient pairs to zero with any divergence-free circulation. -/
theorem gradient_orthogonal (D : Matrix V S ℝ) (φ : V → ℝ) (closed : D *ᵥ R = 0) :
    (Dᵀ *ᵥ φ) ⬝ᵥ R = 0 := by
  rw [Matrix.mulVec_transpose, ← Matrix.dotProduct_mulVec, closed, dotProduct_zero]

/-- With stationary gradients on both copies, the probes supply the whole correction. -/
theorem stationary_from_probes (D : Matrix V S ℝ) (φ ψ : V → ℝ)
    (full : E = Dᵀ *ᵥ φ) (empty : U = Dᵀ *ᵥ ψ)
    (blank : U = E + W - R) (closed : D *ᵥ R = 0) :
    E ⬝ᵥ E - U ⬝ᵥ U = -((E + W) ⬝ᵥ (E + W) - E ⬝ᵥ E) + W ⬝ᵥ R := by
  have hu : U ⬝ᵥ R = 0 := by rw [empty, gradient_orthogonal D ψ closed]
  rw [stationary_difference blank hu]
  rw [blank, add_sub_assoc, add_dotProduct, full, gradient_orthogonal D φ closed, zero_add] at hu
  rw [probe_correction hu]

/-- Each neutral group contains a lower and three suppliers. Even exact group totals
allow a shift of the lower price offset by a third of the shift per supplier. -/
theorem neutral_group_offset (copies : ℕ) (lower supplier shift : ℝ) :
    copies * ((lower + shift) + 3 * (supplier - shift / 3)) =
      copies * (lower + 3 * supplier) := by
  ring

end ReciprocalSeam.Row02.LightBalance
