import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.Data.Real.Basic

open scoped Matrix

namespace ReciprocalSeam.StationarySource

private theorem nonzero_step {ι : Type*} {h : ℝ} (hn : h ≠ 0) (x : ι → ℝ)
    (hx : h • x = 0) : x = 0 := by
  funext i
  have hi : h * x i = 0 := congrFun hx i
  exact (mul_eq_zero.mp hi).resolve_left hn

private theorem curl_adjoint_null {L F : Type*} [Fintype L] [Fintype F]
    (C : Matrix L F ℝ) (e : L → ℝ) (he : C *ᵥ (C.transpose *ᵥ e) = 0) :
    C.transpose *ᵥ e = 0 := by
  apply dotProduct_self_eq_zero.mp
  calc
    (C.transpose *ᵥ e) ⬝ᵥ (C.transpose *ᵥ e) =
        e ⬝ᵥ (C *ᵥ (C.transpose *ᵥ e)) := by
      rw [Matrix.dotProduct_mulVec, Matrix.vecMul_transpose, dotProduct_comm]
    _ = 0 := by rw [he, dotProduct_zero]

/-- Three equal magnetic contributions to successive signed electric seam
comparisons on a quiet source-free chart must all be zero. -/
theorem repeated_contribution_zero {L F : Type*} [Fintype L] [Fintype F]
    (C : Matrix L F ℝ) (h : ℝ) (hn : h ≠ 0)
    (e₁ e₂ : L → ℝ) (b₁ b₂ b₃ : F → ℝ)
    (second_face : b₂ = b₁ - h • (C.transpose *ᵥ e₁))
    (second_seam : e₂ = e₁ + h • (C *ᵥ b₂))
    (third_face : b₃ = b₂ - h • (C.transpose *ᵥ e₂))
    (first_repeat : C *ᵥ b₁ = C *ᵥ b₂)
    (second_repeat : C *ᵥ b₂ = C *ᵥ b₃) : C *ᵥ b₂ = 0 := by
  have step (b b' : F → ℝ) (e : L → ℝ)
      (hb : b' = b - h • (C.transpose *ᵥ e)) (hr : C *ᵥ b = C *ᵥ b') :
      C.transpose *ᵥ e = 0 := by
    rw [hb, Matrix.mulVec_sub, Matrix.mulVec_smul] at hr
    apply curl_adjoint_null C e
    apply nonzero_step hn
    have hz := congrArg (fun x => C *ᵥ b - x) hr
    simpa using hz.symm
  have first_closed := step b₁ b₂ e₁ second_face first_repeat
  have second_closed := step b₂ b₃ e₂ third_face second_repeat
  rw [second_seam, Matrix.mulVec_add, Matrix.mulVec_smul, first_closed, zero_add]
    at second_closed
  have hclosed := nonzero_step hn _ second_closed
  apply dotProduct_self_eq_zero.mp
  calc
    (C *ᵥ b₂) ⬝ᵥ (C *ᵥ b₂) = (C.transpose *ᵥ (C *ᵥ b₂)) ⬝ᵥ b₂ := by
      rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose]
    _ = 0 := by rw [hclosed, zero_dotProduct]

/-- Starting from zero face values, the reachable face subspace is the image
of the adjoint. Its invisible part is zero. -/
theorem reachable_face_null {L F : Type*} [Fintype L] [Fintype F]
    (C : Matrix L F ℝ) (e : L → ℝ) (b : F → ℝ)
    (reachable : b = C.transpose *ᵥ e) (invisible : C *ᵥ b = 0) : b = 0 := by
  rw [reachable] at invisible ⊢
  exact curl_adjoint_null C e invisible

end ReciprocalSeam.StationarySource
