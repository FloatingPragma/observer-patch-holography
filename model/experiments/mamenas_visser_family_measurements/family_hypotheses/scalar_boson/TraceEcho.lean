import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Algebra.BigOperators.Fin

namespace MamenasVisserScalarEcho

abbrev Turn := Matrix (Fin 3) (Fin 3) ℝ

/-- Coefficient on the outgoing pair (i,j) from the unnormalized diagonal tag. -/
noncomputable def diagonalTransfer (A B : Turn) (i j : Fin 3) : ℝ :=
  ∑ k, A i k * B j k

/-- The two normalized diagonal tags supply the factor of one third. -/
noncomputable def scalarAmplitude (A B : Turn) : ℝ :=
  (∑ i, diagonalTransfer A B i i) / 3

theorem transferred_tag (A B : Turn) (i j : Fin 3) :
    diagonalTransfer A B i j = (A * B.transpose) i j := rfl

theorem scalar_from_constituents (A B : Turn) :
    scalarAmplitude A B = (A * B.transpose).trace / 3 := rfl

theorem common_turn_fixes_trace (A : Turn) (h : A * A.transpose = 1) :
    scalarAmplitude A A = 1 := by
  rw [scalar_from_constituents, h]
  norm_num [Matrix.trace, Matrix.diag, Fin.sum_univ_succ]

theorem commuting_echo_refocuses (A B : Turn) (hc : B * A = A * B)
    (ho : (A * B) * (A * B).transpose = 1) :
    scalarAmplitude (B * A) (A * B) = 1 := by
  rw [hc]
  exact common_turn_fixes_trace _ ho

/-- A scalar return below one in the crossed experiment rules out commutation. -/
theorem return_below_one_implies_noncommutation (A B : Turn)
    (ho : (A * B) * (A * B).transpose = 1)
    (hr : scalarAmplitude (B * A) (A * B) ^ 2 < 1) : B * A ≠ A * B := by
  intro h
  rw [commuting_echo_refocuses A B h ho] at hr
  norm_num at hr

/-- Squared Frobenius distance of two real turns from the measured trace amplitude. -/
theorem distance_sq_from_trace (A B : Turn) (ha : A * A.transpose = 1)
    (hb : B * B.transpose = 1) :
    (∑ i, ∑ j, (A i j - B i j) ^ 2) = 6 - 6 * scalarAmplitude A B := by
  have hA := common_turn_fixes_trace A ha
  have hB := common_turn_fixes_trace B hb
  simp [scalarAmplitude, diagonalTransfer, Fin.sum_univ_succ] at hA hB ⊢
  linear_combination 3 * hA + 3 * hB

end MamenasVisserScalarEcho
