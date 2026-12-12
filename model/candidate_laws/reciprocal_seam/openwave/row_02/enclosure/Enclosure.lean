import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-! Finite field differences. D measures outward flux and C circulations.
    The argument permits a common time-dependent field in the two trials. -/

open scoped Matrix
namespace ReciprocalSeam.Row02.Enclosure

variable {S V F : Type*} [Fintype S] [Fintype V] [Fintype F]

omit [Fintype F] in
theorem gradient (D : Matrix V S ℝ) (C : Matrix S F ℝ) (r : V → ℝ)
    (closed : D * C = 0) : Cᵀ *ᵥ (Dᵀ *ᵥ r) = 0 := by
  rw [Matrix.mulVec_mulVec, ← Matrix.transpose_mul, closed,
    Matrix.transpose_zero, Matrix.zero_mulVec]

/-- Free step of the difference in two records, with an arbitrary common face kick map. -/
def next (C : Matrix S F ℝ) (K : (F → ℝ) → (F → ℝ)) (h : ℝ)
    (p : (S → ℝ) × (F → ℝ)) :=
  let b := p.2 - h • K (Cᵀ *ᵥ p.1)
  (p.1 + h • (C *ᵥ b), b)

theorem persists (C : Matrix S F ℝ) (g : S → ℝ)
    (K : (F → ℝ) → (F → ℝ)) (h : ℝ) (n : ℕ)
    (noTurn : Cᵀ *ᵥ g = 0) (zero : K 0 = 0) :
    (next C K h)^[n] (g, 0) = (g, 0) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih]
    simp [next, noTurn, zero]

/-- The factor 36 is suppressed. b stands for the magnetic part of the
    mixed term, after multiplication by the step size. -/
theorem bill (D : Matrix V S ℝ) (C : Matrix S F ℝ) (r : V → ℝ)
    (g E : S → ℝ) (b : F → ℝ) (closed : D * C = 0) (step : g = Dᵀ *ᵥ r) :
    (E + g) ⬝ᵥ (E + g) - (E + g) ⬝ᵥ (C *ᵥ b)
      - (E ⬝ᵥ E - E ⬝ᵥ (C *ᵥ b)) = g ⬝ᵥ g + 2 * (r ⬝ᵥ (D *ᵥ E)) := by
  have pair (v : S → ℝ) : g ⬝ᵥ v = r ⬝ᵥ (D *ᵥ v) := by
    rw [step, Matrix.mulVec_transpose, ← Matrix.dotProduct_mulVec]
  have turn : g ⬝ᵥ (C *ᵥ b) = 0 := by
    rw [pair, Matrix.mulVec_mulVec, closed, Matrix.zero_mulVec, dotProduct_zero]
  rw [add_dotProduct, dotProduct_add, dotProduct_add, add_dotProduct, turn,
      dotProduct_comm E g, pair E]
  ring

theorem no_gain (m dm k μ : ℝ) (changed : dm ≠ 0)
    (before : μ = k * m) (after : μ = k * (m + dm)) : k = 0 := by
  rw [mul_add, ← before] at after
  exact (mul_eq_zero.mp (add_left_cancel (show μ + k * dm = μ + 0 by
    rw [← after, add_zero]))).resolve_right changed

end ReciprocalSeam.Row02.Enclosure
