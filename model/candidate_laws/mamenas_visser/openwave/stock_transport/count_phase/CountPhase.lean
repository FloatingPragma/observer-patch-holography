import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose

set_option autoImplicit false

/-!
# Common central phase after a count commitment

The sharp count retains all coherence among the basis words that share its
record. The common central action multiplies the entire resulting branch by
one phase, including for a matrix indexed by the material and a spectator.
-/

namespace MamenasVisser.CountPhase

open Matrix

noncomputable section

abbrev Mat (d : ℕ) := Matrix (Fin d) (Fin d) ℂ

def countProjector {d : ℕ} (count : Fin d → ℕ) (n : ℕ) : Mat d :=
  Matrix.diagonal fun i => if count i = n then 1 else 0

def commonPhase {d : ℕ} (count : Fin d → ℕ) (z : ℂ) : Mat d :=
  Matrix.diagonal fun i => z ^ (count i)

/-- The projector commits a count and leaves the words within that count intact. -/
theorem common_phase_on_count {d : ℕ} (count : Fin d → ℕ) (n : ℕ) (z : ℂ) :
    commonPhase count z * countProjector count n = z ^ n • countProjector count n := by
  rw [commonPhase, countProjector, Matrix.diagonal_mul_diagonal]
  ext i j
  by_cases h : i = j
  · subst j
    by_cases hi : count i = n <;> simp [hi]
  · simp [Matrix.diagonal_apply_ne, h]

/-- `S` is the retained sign branch. `W` is the common traceless turn. -/
theorem retained_count_branch {d : ℕ} (count : Fin d → ℕ) (n : ℕ) (z : ℂ)
    (W S : Mat d) :
    W * (commonPhase count z * countProjector count n) * S =
      z ^ n • (W * countProjector count n * S) := by
  rw [common_phase_on_count, mul_smul_comm, smul_mul_assoc]

/-- Compare one complete retained output, including all common readout references. -/
theorem retained_count_output {d : ℕ} (count : Fin d → ℕ) (n : ℕ) (z : ℂ)
    (hz : z * star z = 1) (W S X : Mat d) :
    let full := W * (commonPhase count z * countProjector count n) * S
    let traceless := W * countProjector count n * S
    full * X * fullᴴ = traceless * X * tracelessᴴ := by
  dsimp only
  rw [retained_count_branch, conjTranspose_smul, smul_mul_assoc, smul_mul_assoc,
    mul_smul_comm, smul_smul, star_pow, ← mul_pow, hz, one_pow, one_smul]

end
end MamenasVisser.CountPhase
