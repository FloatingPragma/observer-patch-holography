import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.WindingRead

open scoped BigOperators

/-- The difference of the two real-quadrature counts arises from the
interference of the two amplitudes at the same terminal record. -/
theorem port_difference (parked moved : ℂ) :
    Complex.normSq (parked + moved) - Complex.normSq (parked - moved) =
      4 * (parked * star moved).re := by
  simp [Complex.normSq_apply, Complex.mul_re]
  ring

/-- If every terminal record is possible in at most one arm, no terminal
record can carry the interference. Choosing a phase for the moving arm
preserves this implication. -/
theorem distinct_records_remove_fringe {Record : Type*} [Fintype Record]
    (parked moved : Record → ℂ) (phase : ℂ)
    (which : ∀ r, parked r = 0 ∨ moved r = 0) :
    (∑ r, Complex.normSq (parked r + phase * moved r)) =
      ∑ r, Complex.normSq (parked r - phase * moved r) := by
  refine Finset.sum_congr rfl fun r _ => ?_
  rcases which r with h | h <;> simp [h]

end OPH.MamenasVisser.WindingRead
