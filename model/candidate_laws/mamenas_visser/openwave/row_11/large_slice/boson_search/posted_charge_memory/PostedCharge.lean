import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Algebra.Group.Action.Defs
import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Basis.Basic

namespace OPH.MamenasVisser.PostedCharge

variable {E : Type*} [AddCommGroup E] [Module ℂ E]

/-- Fixed-setting posted branches compose without changing the measured charge. -/
theorem word_commutes (Q : Module.End ℂ E) (word : List (Module.End ℂ E))
    (preserved : ∀ T ∈ word, Commute T Q) : Commute word.prod Q := by
  induction word with
  | nil => simp
  | cons T word ih =>
    rw [List.prod_cons]
    exact (preserved T (by simp)).mul_left (ih fun S h => preserved S (by simp [h]))

/-- Arbitrary phase weights and a common final flag read keep the same charge.
Each member is an already composed amplitude branch. -/
theorem coherent_sum_commutes (Q : Module.End ℂ E)
    (arms : List (ℂ × Module.End ℂ E))
    (preserved : ∀ a ∈ arms, Commute a.2 Q) :
    Commute (arms.map fun a => a.1 • a.2).sum Q := by
  induction arms with
  | nil => simp
  | cons a arms ih =>
    rw [List.map_cons, List.sum_cons]
    exact ((preserved a (by simp)).smul_left a.1).add_left
      (ih fun b h => preserved b (by simp [h]))

/-- The uncharged address cannot give a charged click on a fixed branch. -/
theorem no_gain {T Q : Module.End ℂ E} (preserved : Commute T Q)
    (ψ : E) (initial : Q ψ = 0) : Q (T ψ) = 0 := by
  have h := DFunLike.congr_fun preserved.eq ψ
  simpa [Module.End.mul_apply, initial] using h.symm

/-- The charged address cannot lose its charge on a fixed branch. -/
theorem no_loss {T Q : Module.End ℂ E} (preserved : Commute T Q)
    (ψ : E) (initial : Q ψ = ψ) : Q (T ψ) = T ψ := by
  have h := DFunLike.congr_fun preserved.eq ψ
  simpa [Module.End.mul_apply, initial] using h.symm

/-- A commuting action cannot realize either unit charged-current ladder. -/
theorem no_unit_step {T Q : Module.End ℂ E} (preserved : Commute T Q)
    (step : Q * T - T * Q = T ∨ Q * T - T * Q = -T) : T = 0 := by
  rw [preserved.eq, sub_self] at step
  rcases step with h | h
  · exact h.symm
  · simpa using h.symm

end OPH.MamenasVisser.PostedCharge
