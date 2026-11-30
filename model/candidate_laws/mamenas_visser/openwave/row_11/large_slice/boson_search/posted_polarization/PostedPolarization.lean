import Mathlib.LinearAlgebra.TensorProduct.Map
import ObserverPatchHolography.ChargedSpinTransport

open scoped TensorProduct BigOperators

namespace OPH.PostedPolarization

variable {A B : Type*} [AddCommMonoid A] [Module ℂ A] [AddCommMonoid B] [Module ℂ B]

/-- Fix a complete public record, including branch and local admission labels.
Each retained material operation on that record has two local linear factors. -/
def localWord {V : Type*} [AddCommMonoid V] [Module ℂ V] :
    List (V →ₗ[ℂ] V) → V → V
  | [], x => x
  | f :: rest, x => localWord rest (f x)

def joinedWord :
    List ((A →ₗ[ℂ] A) × (B →ₗ[ℂ] B)) → A ⊗[ℂ] B → A ⊗[ℂ] B
  | [], z => z
  | (f, g) :: rest, z => joinedWord rest (TensorProduct.map f g z)

/-- For each record word, arbitrary earlier-outcome dependence of the factors
is allowed. The initial product across the cut stays a product on that branch. -/
theorem joinedWord_tmul (word : List ((A →ₗ[ℂ] A) × (B →ₗ[ℂ] B))) (a : A) (b : B) :
    joinedWord word (a ⊗ₜ[ℂ] b) =
      localWord (word.map Prod.fst) a ⊗ₜ[ℂ] localWord (word.map Prod.snd) b := by
  induction word generalizing a b with
  | nil => rfl
  | cons turn word ih =>
      rcases turn with ⟨f, g⟩
      simp only [joinedWord, TensorProduct.map_tmul, List.map_cons, localWord]
      exact ih (f a) (g b)

theorem joinedWord_read_tmul (word : List ((A →ₗ[ℂ] A) × (B →ₗ[ℂ] B)))
    (readLeft : A →ₗ[ℂ] (Fin 2 → ℂ)) (readRight : B →ₗ[ℂ] (Fin 2 → ℂ))
    (a : A) (b : B) :
    TensorProduct.map readLeft readRight (joinedWord word (a ⊗ₜ[ℂ] b)) =
      readLeft (localWord (word.map Prod.fst) a) ⊗ₜ[ℂ]
        readRight (localWord (word.map Prod.snd) b) := by
  rw [joinedWord_tmul, TensorProduct.map_tmul]

/-- The final local maps include admission before choosing a polarization
axis. Every admitted record obeys the raw Pauli bound. The branch weight
can encode any finite distribution of classical bookings. -/
theorem posted_pauli_bound
    {I : Type*} (labels : Finset I) (weight : I → ℝ)
    (nonnegative : ∀ i ∈ labels, 0 ≤ weight i)
    (word : I → List ((A →ₗ[ℂ] A) × (B →ₗ[ℂ] B)))
    (left : I → A) (right : I → B)
    (readLeft : I → A →ₗ[ℂ] (Fin 2 → ℂ)) (readRight : I → B →ₗ[ℂ] (Fin 2 → ℂ)) :
    let a i := readLeft i (localWord ((word i).map Prod.fst) (left i))
    let b i := readRight i (localWord ((word i).map Prod.snd) (right i))
    (∑ i ∈ labels, weight i *
      (OPH.ChargedSpinTransport.xxNumerator (a i 0 * b i 0) (a i 0 * b i 1)
          (a i 1 * b i 0) (a i 1 * b i 1) -
        OPH.ChargedSpinTransport.yyNumerator (a i 0 * b i 0) (a i 0 * b i 1)
          (a i 1 * b i 0) (a i 1 * b i 1) +
        OPH.ChargedSpinTransport.zzNumerator (a i 0 * b i 0) (a i 0 * b i 1)
          (a i 1 * b i 0) (a i 1 * b i 1))) ≤
    ∑ i ∈ labels, weight i *
      OPH.ChargedSpinTransport.spinAdmission (a i 0 * b i 0) (a i 0 * b i 1)
        (a i 1 * b i 0) (a i 1 * b i 1) := by
  dsimp only
  apply OPH.ChargedSpinTransport.separable_pauli_bound labels weight nonnegative

end OPH.PostedPolarization
