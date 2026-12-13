import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Abel

namespace ReciprocalSeam.LocalEnergy

/-- Eliminate the unknown output on the nearby links using the calibrated dual. -/
theorem contraction (change current j acc err field : ℝ)
    (flux : field = j * change + err)
    (balance : acc = -field + 2*j*current) :
    j*(change-2*current) = -acc-err := by
  linarith

/-- Projection P plus twice an off-diagonal current fails idempotence unless
    the current vanishes. Self-adjointness is used separately for j²=0 → j=0. -/
theorem projection_defect {A : Type*} [Ring A] (p j : A)
    (hp : p*p=p) (off : p*j+j*p=j) :
    (p+j+j)*(p+j+j)-(p+j+j) = j*j+j*j+j*j+j*j := by
  simp only [add_mul, mul_add, hp]
  rw [show j*p=j-p*j from by exact (eq_sub_iff_add_eq.mpr ((add_comm _ _).trans off))]
  abel

/-- Scalar upper bounds on errors at the outer electric readers. -/
theorem four_preparations (epsilon weight change current acc err : ℝ)
    (p : change ≤ 1/2) (g : 3/4 < current)
    (identity : 3*(change-2*current) = -acc-err)
    (bound : acc+err ≤ weight * epsilon) : 3 < weight * epsilon := by
  linarith

/-- If a pulse gives zero gain on the incoherent mixture at nonzero
    field response and transfer, its timing is restricted to two values. -/
theorem timing (p : ℝ) (zero : p*(2*p-1)=0) :
    p=0 ∨ p=1/2 := by
  rcases mul_eq_zero.mp zero with h | h
  · exact Or.inl h
  · right
    linarith

end ReciprocalSeam.LocalEnergy
