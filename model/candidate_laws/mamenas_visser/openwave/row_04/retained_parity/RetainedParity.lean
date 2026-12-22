import Mathlib.Algebra.Ring.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.RetainedParity

/-- Z is the central isotypic projector on the alternating occupied input. -/
theorem no_forbidden_block {M : Type*} [Ring M] (Z V source target : M)
    (within : Z * source = source) (away : target * Z = 0)
    (equivariant : V * Z = Z * V) : target * V * source = 0 := by
  calc
    target * V * source = target * V * (Z * source) := by rw [within]
    _ = target * (V * Z) * source := by simp only [mul_assoc]
    _ = target * (Z * V) * source := by rw [equivariant]
    _ = (target * Z) * V * source := by simp only [mul_assoc]
    _ = 0 := by rw [away]; simp

/-- Orthogonal outcomes give a directly testable upper bound for a changed count. -/
theorem leakage_le_nontrivial_environment
    (changedScalar changedNontrivial keptNontrivial : ℝ)
    (scalar_forbidden : changedScalar = 0) (kept : 0 ≤ keptNontrivial) :
    changedScalar + changedNontrivial ≤ changedNontrivial + keptNontrivial := by
  linarith

/-- A complementarily read address pointer can be corrected on that same branch. -/
theorem phase_correction {M : Type*} [Monoid M] (z v : M) (involution : z*z=1) :
    z*(z*v)=v := by rw [← mul_assoc, involution, one_mul]

end OPH.MamenasVisser.RetainedParity
