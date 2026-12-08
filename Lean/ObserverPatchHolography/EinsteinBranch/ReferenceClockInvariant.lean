import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# A conserved witness of an observer's reference clock

WHAT IS PROVED.  Finite complex matrices.  An observer's reference clock has
the generator `H = E + λ • P` with two effects `E` and `P`.  For a state `ρ` the
effects are read as the numbers `tr(ρ E)` and `tr(ρ P)`, and the witness is
`W = tr(ρ E) + λ * tr(ρ P) = tr(ρ H)` (`witness_two_queries`).

* If the evolution is `ρ ↦ U ρ Uᴴ` with `Uᴴ U = 1` and `U H = H U`, the witness
  is unchanged (`witness_conserved`).
* The same holds along a family `U s` whose members satisfy both conditions,
  read at any reparameterized time `f t` (`witness_reparameterization`).
* If the evolution conserves a changed generator `H + d • P`, the witness
  moves by `-d` times the change of `tr(ρ P)` (`changed_generator_witness`).
* Two readings of the witness that differ by more than the sum of their
  allowances exclude `U H = H U` (`witness_excludes_reference` for complex
  readings, `witness_excludes_reference_re` for real readings of the real part).
* A zero witness change does not imply `U H = H U`.  For `H = diag(1, 0)`, the
  state `ρ = 1/2` and the swap `U`, the state and the witness are unchanged
  while `U H ≠ H U` (`zero_witness_not_sufficient`).

The hypothesis `Uᴴ U = 1` is the unitarity of `U`: for square matrices over a
finite index type it is equivalent to `U Uᴴ = 1`.

USE.  An observer who holds a reference clock with generator `H` compares the
witness before and after a recorded evolution.  For Hermitian `H` every
`exp(-i s H)` is unitary and commutes with `H`, at every real `s`, so the
comparison does not depend on how the clock's own time is parameterized.  A
resolved change of the witness excludes evolution by the reference generator,
and `changed_generator_witness` relates the size of the change to a shift `d`
of the generator along `P`.  The example shows that an unchanged witness is a
necessary condition and no proof of the reference generator.

DECLARED INPUTS.  The state `ρ`, the effects `E` and `P`, the coefficient `λ`,
the shift `d`, the evolution `U` and the readings `w0`, `w1` with their
allowances enter as matrices and numbers.  The module proves trace algebra.  It
does not prove the two properties of `exp(-i s H)` quoted above, and it does
not establish that an observer's clock has a generator of this form, that a
recorded evolution is unitary, or that a recorded frequency equals one of the
traces.

Axiom audit.  The module adds no axiom and uses no native decision procedure.
The audit lines at the end of the file show at most `propext`,
`Classical.choice` and `Quot.sound`.
-/

namespace OPH.EinsteinBranch.ReferenceClock

open Matrix

/-- **The witness is two queries.**  For the generator `E + λ • P` the witness
`tr(ρ (E + λ • P))` is the reading of `E` plus `λ` times the reading of `P`. -/
theorem witness_two_queries {n : Type*} [Fintype n] (ρ E P : Matrix n n ℂ) (lam : ℂ) :
    trace (ρ * (E + lam • P)) = trace (ρ * E) + lam * trace (ρ * P) := by
  rw [Matrix.mul_add, Matrix.trace_add, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul]

/-- **The witness is conserved.**  An evolution `ρ ↦ U ρ Uᴴ` with `Uᴴ U = 1`
that commutes with `H` leaves `tr(ρ H)` unchanged. -/
theorem witness_conserved {n : Type*} [Fintype n] [DecidableEq n]
    (U ρ H : Matrix n n ℂ) (hU : Uᴴ * U = 1) (hc : U * H = H * U) :
    trace (U * ρ * Uᴴ * H) = trace (ρ * H) :=
  calc trace (U * ρ * Uᴴ * H)
      = trace (Uᴴ * H * (U * ρ)) := by
        rw [Matrix.mul_assoc (U * ρ) Uᴴ H, Matrix.trace_mul_comm]
    _ = trace (Uᴴ * (H * U) * ρ) := by simp only [Matrix.mul_assoc]
    _ = trace (Uᴴ * (U * H) * ρ) := by rw [hc]
    _ = trace (Uᴴ * U * H * ρ) := by simp only [Matrix.mul_assoc]
    _ = trace (H * ρ) := by rw [hU, Matrix.one_mul]
    _ = trace (ρ * H) := Matrix.trace_mul_comm H ρ

/-- **Reparameterization.**  Along a family `U s` of unitaries that commute
with `H`, the witness at the reparameterized time `f t` equals the initial
witness, for every function `f` and every `t`. -/
theorem witness_reparameterization {n : Type*} [Fintype n] [DecidableEq n]
    (U : ℝ → Matrix n n ℂ) (ρ H : Matrix n n ℂ)
    (hU : ∀ s, (U s)ᴴ * U s = 1) (hc : ∀ s, U s * H = H * U s)
    (f : ℝ → ℝ) (t : ℝ) :
    trace (U (f t) * ρ * (U (f t))ᴴ * H) = trace (ρ * H) :=
  witness_conserved (U (f t)) ρ H (hU (f t)) (hc (f t))

/-- **Changed generator.**  If the evolution commutes with `H + d • P`, the
witness of `H` moves by `-d` times the change in the reading of `P`. -/
theorem changed_generator_witness {n : Type*} [Fintype n] [DecidableEq n]
    (U ρ H P : Matrix n n ℂ) (d : ℂ) (hU : Uᴴ * U = 1)
    (hc : U * (H + d • P) = (H + d • P) * U) :
    trace (U * ρ * Uᴴ * H) - trace (ρ * H) =
      -d * (trace (U * ρ * Uᴴ * P) - trace (ρ * P)) := by
  have h := witness_conserved U ρ (H + d • P) hU hc
  rw [witness_two_queries, witness_two_queries] at h
  linear_combination h

/-- **A resolved witness change excludes the reference generator.**  If the
readings `w0` and `w1` are within `e0` and `e1` of the witness before and after
the evolution, and they differ by more than `e0 + e1`, then `U` does not
commute with `H`. -/
theorem witness_excludes_reference {n : Type*} [Fintype n] [DecidableEq n]
    (U ρ H : Matrix n n ℂ) (w0 w1 : ℂ) (e0 e1 : ℝ) (hU : Uᴴ * U = 1)
    (h0 : ‖w0 - trace (ρ * H)‖ ≤ e0)
    (h1 : ‖w1 - trace (U * ρ * Uᴴ * H)‖ ≤ e1)
    (hgap : e0 + e1 < ‖w1 - w0‖) :
    U * H ≠ H * U := by
  intro hc
  rw [witness_conserved U ρ H hU hc] at h1
  have htri : ‖w1 - w0‖ ≤ ‖w1 - trace (ρ * H)‖ + ‖w0 - trace (ρ * H)‖ := by
    have hsplit : w1 - w0 = (w1 - trace (ρ * H)) - (w0 - trace (ρ * H)) := by ring
    rw [hsplit]
    exact norm_sub_le _ _
  linarith

/-- The same exclusion for real readings of the real part of the witness. -/
theorem witness_excludes_reference_re {n : Type*} [Fintype n] [DecidableEq n]
    (U ρ H : Matrix n n ℂ) (w0 w1 e0 e1 : ℝ) (hU : Uᴴ * U = 1)
    (h0 : |w0 - (trace (ρ * H)).re| ≤ e0)
    (h1 : |w1 - (trace (U * ρ * Uᴴ * H)).re| ≤ e1)
    (hgap : e0 + e1 < |w1 - w0|) :
    U * H ≠ H * U := by
  intro hc
  rw [witness_conserved U ρ H hU hc] at h1
  have htri : |w1 - w0| ≤ |w1 - (trace (ρ * H)).re| + |w0 - (trace (ρ * H)).re| := by
    have hsplit : w1 - w0 =
        (w1 - (trace (ρ * H)).re) - (w0 - (trace (ρ * H)).re) := by ring
    rw [hsplit]
    exact abs_sub _ _
  linarith

/-! ## A zero witness change is not sufficient -/

/-- The generator `diag(1, 0)`.  It is `E + λ • P` with `E = diag(1, 0)` and
`λ = 0`. -/
def exampleGenerator : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, 0]

/-- The maximally mixed state `1/2` on two levels. -/
noncomputable def exampleState : Matrix (Fin 2) (Fin 2) ℂ := !![1 / 2, 0; 0, 1 / 2]

/-- The swap of the two levels. -/
def exampleSwap : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]

/-- **A zero witness change is not sufficient.**  The swap is unitary, leaves
the maximally mixed state and with it the witness of `diag(1, 0)` unchanged,
and does not commute with `diag(1, 0)`. -/
theorem zero_witness_not_sufficient :
    exampleSwapᴴ * exampleSwap = 1 ∧
      exampleSwap * exampleState * exampleSwapᴴ = exampleState ∧
      trace (exampleSwap * exampleState * exampleSwapᴴ * exampleGenerator) -
        trace (exampleState * exampleGenerator) = 0 ∧
      exampleSwap * exampleGenerator ≠ exampleGenerator * exampleSwap := by
  have hstar : exampleSwapᴴ = exampleSwap := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [exampleSwap, Matrix.conjTranspose_apply]
  have hinv : exampleSwap * exampleSwap = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [exampleSwap, Matrix.mul_apply, Fin.sum_univ_two]
  have hstate : exampleSwap * exampleState * exampleSwap = exampleState := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [exampleSwap, exampleState, Matrix.mul_apply, Fin.sum_univ_two]
  refine ⟨by rw [hstar, hinv], by rw [hstar, hstate], by rw [hstar, hstate, sub_self], ?_⟩
  intro h
  have h01 := congrFun (congrFun h 0) 1
  simp [exampleSwap, exampleGenerator, Matrix.mul_apply, Fin.sum_univ_two] at h01

/-! ## Sorry and axiom audit -/

assert_no_sorry witness_two_queries
assert_no_sorry witness_conserved
assert_no_sorry witness_reparameterization
assert_no_sorry changed_generator_witness
assert_no_sorry witness_excludes_reference
assert_no_sorry witness_excludes_reference_re
assert_no_sorry zero_witness_not_sufficient

#print axioms witness_two_queries
#print axioms witness_conserved
#print axioms witness_reparameterization
#print axioms changed_generator_witness
#print axioms witness_excludes_reference
#print axioms witness_excludes_reference_re
#print axioms zero_witness_not_sufficient

end OPH.EinsteinBranch.ReferenceClock
