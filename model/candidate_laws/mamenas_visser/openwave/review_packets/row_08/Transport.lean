import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace OPH.MamenasVisser.StockTransport

/-- Arrival rejects the initial-location branch and leaves the entire exchanged
vector, including any unsampled reference, with its common sign and amplitude. -/
theorem transfer_vector {V W : Type*} [AddCommGroup V] [Module ℂ V]
    [AddCommGroup W] [Module ℂ W] (arrive : V →ₗ[ℂ] W)
    (home moved : V) (σ : ℂ) (unused : arrive home = 0) :
    arrive (((1/2 : ℂ) • (home+σ • moved))) =
      ((1/2 : ℂ)*σ) • arrive moved := by
  simp [unused, smul_smul]

/-- The complete four ternary bases give I+3|Phi><Phi|. After summing the
two roots-of-unity characters, this is the integer identity for each of
the 81 matrix entries. The computational basis contributes the first term. -/
theorem four_basis_integer_kernel : ∀ a b c d : Fin 3,
    ((if a=b ∧ b=c ∧ c=d then 1 else 0) +
      (if a+d=b+c ∧ a*a+d*d=b*b+c*c then 1 else 0) : ℤ) =
    (if a=c ∧ b=d then 1 else 0) + (if a=b ∧ c=d then 1 else 0) := by
  decide

/-- With normalized arriving state, the four same-label probabilities sum
to one plus three times its reference fidelity. -/
theorem fidelity_read (p₀ p₁ p₂ p₃ f : ℝ)
    (meter : p₀+p₁+p₂+p₃=1+3*f) :
    (p₀+p₁+p₂+p₃-1)/3=f := by rw [meter]; ring

/-- Two equal intervals with an independent half-chance to progress each
time multiply their arrival record. -/
theorem path_extend (n : ℕ) :
    (1/2 : ℚ)^n * (1/2) = (1/2 : ℚ)^(n+1) := (pow_succ _ _).symm

end OPH.MamenasVisser.StockTransport

