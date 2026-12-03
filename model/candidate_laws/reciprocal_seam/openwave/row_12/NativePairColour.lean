import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.NormNum

/-! Conditional detector law for two independently referenced colour stocks.
The pair register below represents the joint probabilities of the two local
observers. The physical premises are separately tested on the source and route.
-/

namespace ReciprocalSeam.NativePairColour

abbrev Colour := Fin 3
abbrev Pair := Colour × Colour
abbrev Operator := Matrix Pair Pair ℂ

def pairSwap : Operator := Matrix.of (fun i j => if i = (j.2, j.1) then 1 else 0)
noncomputable def odd : Operator := (1 / 2 : ℂ) • (1 - pairSwap)
noncomputable def mixed : Operator := (1 / 9 : ℂ) • 1

/-- Independent sharp charge heralds selecting the three colour levels leave
the two unread local references equally weighted on nine colour words. A lossless
transport on that sector preserves all joint detector probabilities. -/
theorem transported_comparison (u undo : Operator) (reversible : u * undo = 1) :
    u * mixed * undo = mixed := by
  simp [mixed, reversible]

theorem pair_swap_trace : Matrix.trace pairSwap = 3 := by
  have diagonal : (Finset.univ.filter (fun p : Pair => p = (p.2, p.1))).card = 3 := by
    decide
  simp [Matrix.trace, Matrix.diag, pairSwap, diagonal]

/-- The antisymmetric colour comparison on the independent two-stock
source reads one third. The orthogonal symmetric sector reads two thirds. -/
theorem odd_reading : Matrix.trace (odd * mixed) = 1 / 3 := by
  simp only [mixed, odd, Matrix.mul_smul, mul_one,
    Matrix.trace_smul, Matrix.trace_sub, Matrix.trace_one, pair_swap_trace,
    Fintype.card_prod, Fintype.card_fin, smul_eq_mul]
  norm_num

theorem even_reading : Matrix.trace ((1 - odd) * mixed) = 2 / 3 := by
  rw [sub_mul, one_mul, Matrix.trace_sub, odd_reading]
  simp only [mixed, Matrix.trace_smul, Matrix.trace_one, Fintype.card_prod,
    Fintype.card_fin, smul_eq_mul]
  norm_num

end ReciprocalSeam.NativePairColour
