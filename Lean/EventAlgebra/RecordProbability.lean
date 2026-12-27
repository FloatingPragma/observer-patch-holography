import EventAlgebra.ExpectationBound
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Records under small errors: the probability bound

WHAT IS READ.  Complex `n × n` matrices with the operator norm (`Matrix.Norms.L2Operator`).  A
state `ρ` (`EventAlgebra.IsState`: positive semidefinite with trace one), a second matrix `ρ'`, a
projection `P` (`EventAlgebra.IsEvent`: Hermitian and idempotent) and a matrix `Phat`, the record
that `P` approximates.  The probability of `P` under `ρ'` is `Tr(ρ' P)`
(`EventAlgebra.bornWeight`).

WHAT IS ASSUMED.  `‖P - Phat‖ ≤ δ` in the operator norm, and `‖ρ' - ρ‖₁ ≤ ε` for the trace norm,
written in its dual form (`TraceNormLE`): `|Tr((ρ' - ρ) Y)| ≤ ε` for every matrix `Y` of operator
norm at most one.  That this dual form is the bound on the sum of the singular values is the
standard duality of the trace norm and the operator norm; the library has no trace norm, and the
duality is not proved here.  Nothing is assumed of `ρ'` and `Phat` beyond the two distances.

WHAT IS PROVED (part (c) of Proposition `prop:records` of the consensus paper, the probability
bound; the commutator bound of part (c) is `OPH.RecordStability.near_records_commute`).
* `event_norm_le`: a projection has operator norm at most one.
* `state_traceNormLE`, `states_traceNormLE_two`: a state has trace norm at most one in the dual
  form, and two states are at trace distance at most two.
* `record_probability_close`: `|Tr(ρ' P) - Tr(ρ Phat)| ≤ ε + δ`.
* `mix_traceNormLE`, `mixed_record_probability_close`: for the state `ρ' = ρ + t (σ - ρ)` that
  mixes in a second state `σ` with weight `t ≥ 0`, the dual bound holds with `ε = 2 t`, so
  `|Tr(ρ' P) - Tr(ρ Phat)| ≤ 2 t + δ` with no hypothesis on a trace norm.

The bound for a state uses `EventAlgebra.norm_expectation_le_l2_opNorm`, `|Tr(ρ M)| ≤ ‖M‖`, which
needs `n ≥ 1` (`NeZero n`); a state exists only then.
-/

namespace OPH.RecordProbability

open Matrix EventAlgebra
open scoped Matrix.Norms.L2Operator

variable {n : ℕ}

/-- **Trace norm at most `ε`, in its dual form.**  `|Tr(X Y)| ≤ ε` for every matrix `Y` of
operator norm at most one. -/
def TraceNormLE (X : Matrix (Fin n) (Fin n) ℂ) (ε : ℝ) : Prop :=
  ∀ Y : Matrix (Fin n) (Fin n) ℂ, ‖Y‖ ≤ 1 → ‖(X * Y).trace‖ ≤ ε

/-- A projection, Hermitian and idempotent, has operator norm at most one. -/
theorem event_norm_le {P : Matrix (Fin n) (Fin n) ℂ} (hP : IsEvent P) : ‖P‖ ≤ 1 :=
  IsStarProjection.norm_le P { isIdempotentElem := hP.2, isSelfAdjoint := hP.1 }

/-- A state has trace norm at most one in the dual form: no reading of norm at most one has an
expectation of modulus above one. -/
theorem state_traceNormLE [NeZero n] {ρ : Matrix (Fin n) (Fin n) ℂ} (hρ : IsState ρ) :
    TraceNormLE ρ 1 :=
  fun Y hY => (norm_expectation_le_l2_opNorm hρ Y).trans hY

/-- Two states are at trace distance at most two in the dual form. -/
theorem states_traceNormLE_two [NeZero n] {ρ σ : Matrix (Fin n) (Fin n) ℂ} (hρ : IsState ρ)
    (hσ : IsState σ) : TraceNormLE (σ - ρ) 2 := by
  intro Y hY
  rw [sub_mul, trace_sub]
  calc ‖(σ * Y).trace - (ρ * Y).trace‖ ≤ ‖(σ * Y).trace‖ + ‖(ρ * Y).trace‖ := norm_sub_le _ _
    _ ≤ 1 + 1 := add_le_add (state_traceNormLE hσ Y hY) (state_traceNormLE hρ Y hY)
    _ = 2 := by norm_num

/-- **Records under small errors keep their probabilities** (Proposition `prop:records` (c),
second claim).  Let `ρ` be a state, `P` a projection within `δ` of the record `Phat` in the operator
norm, and `ρ'` within `ε` of `ρ` in the trace norm (dual form).  Then the probability of `P` under
`ρ'` differs from the probability of the record under `ρ` by at most `ε + δ`:
`|Tr(ρ' P) - Tr(ρ Phat)| ≤ ε + δ`. -/
theorem record_probability_close [NeZero n] {ρ ρ' P Phat : Matrix (Fin n) (Fin n) ℂ} {ε δ : ℝ}
    (hρ : IsState ρ) (hP : IsEvent P) (hδ : ‖P - Phat‖ ≤ δ) (hε : TraceNormLE (ρ' - ρ) ε) :
    ‖bornWeight ρ' P - bornWeight ρ Phat‖ ≤ ε + δ := by
  have e : bornWeight ρ' P - bornWeight ρ Phat
      = ((ρ' - ρ) * P).trace + (ρ * (P - Phat)).trace := by
    simp only [bornWeight, sub_mul, mul_sub, trace_sub]
    ring
  have hx : expectation ρ (P - Phat) = (ρ * (P - Phat)).trace := rfl
  have h2 : ‖(ρ * (P - Phat)).trace‖ ≤ δ := by
    rw [← hx]
    exact (norm_expectation_le_l2_opNorm hρ (P - Phat)).trans hδ
  rw [e]
  calc ‖((ρ' - ρ) * P).trace + (ρ * (P - Phat)).trace‖
      ≤ ‖((ρ' - ρ) * P).trace‖ + ‖(ρ * (P - Phat)).trace‖ := norm_add_le _ _
    _ ≤ ε + δ := add_le_add (hε P (event_norm_le hP)) h2

/-- **Mixing moves a state by at most twice the weight.**  The state `ρ` mixed with a second state
`σ` with weight `t ≥ 0`, `ρ + t (σ - ρ)`, lies within `2 t` of `ρ` in the trace norm (dual form). -/
theorem mix_traceNormLE [NeZero n] {ρ σ : Matrix (Fin n) (Fin n) ℂ} (hρ : IsState ρ)
    (hσ : IsState σ) {t : ℝ} (ht : 0 ≤ t) :
    TraceNormLE ((ρ + (t : ℂ) • (σ - ρ)) - ρ) (2 * t) := by
  intro Y hY
  rw [add_sub_cancel_left, smul_mul_assoc, trace_smul, smul_eq_mul, norm_mul, Complex.norm_real,
    Real.norm_of_nonneg ht]
  have h2 := mul_le_mul_of_nonneg_left (states_traceNormLE_two hρ hσ Y hY) ht
  linarith

/-- **Records under mixing noise.**  If the state `ρ` is mixed with a second state `σ` with weight
`t ≥ 0`, and the projection `P` lies within `δ` of the record `Phat` in the operator norm, then the
probability of `P` after the mixing differs from the probability of the record under `ρ` by at most
`2 t + δ`. -/
theorem mixed_record_probability_close [NeZero n] {ρ σ P Phat : Matrix (Fin n) (Fin n) ℂ}
    {t δ : ℝ} (hρ : IsState ρ) (hσ : IsState σ) (ht : 0 ≤ t) (hP : IsEvent P)
    (hδ : ‖P - Phat‖ ≤ δ) :
    ‖bornWeight (ρ + (t : ℂ) • (σ - ρ)) P - bornWeight ρ Phat‖ ≤ 2 * t + δ :=
  record_probability_close hρ hP hδ (mix_traceNormLE hρ hσ ht)

end OPH.RecordProbability

assert_no_sorry OPH.RecordProbability.event_norm_le
assert_no_sorry OPH.RecordProbability.state_traceNormLE
assert_no_sorry OPH.RecordProbability.states_traceNormLE_two
assert_no_sorry OPH.RecordProbability.record_probability_close
assert_no_sorry OPH.RecordProbability.mix_traceNormLE
assert_no_sorry OPH.RecordProbability.mixed_record_probability_close

#print axioms OPH.RecordProbability.state_traceNormLE
#print axioms OPH.RecordProbability.record_probability_close
#print axioms OPH.RecordProbability.mixed_record_probability_close
