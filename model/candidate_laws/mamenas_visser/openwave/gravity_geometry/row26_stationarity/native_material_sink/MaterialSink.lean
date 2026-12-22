import Mathlib.Tactic

namespace OPH.MamenasVisser.MaterialSink

open scoped BigOperators

/-- The two outer-line observers use the conjugate members of one
independently resolved equally spaced three-line clock. -/
def excess (gap low upper : ℝ) : ℝ := gap * (upper - low)

theorem equal_conjugates_zero_excess (gap low upper : ℝ) (equal : low = upper) :
    excess gap low upper = 0 := by
  simp [excess, equal]

/-- If all the proposed material sink clocks are balanced before and
after, their complete mean rotor budget cannot receive positive work. -/
theorem no_positive_rotor_sink {Port : Type} (scope : Finset Port)
    (gap lowBefore upBefore lowAfter upAfter : Port → ℝ) (payment : ℝ)
    (balanceBefore : ∀ i ∈ scope, lowBefore i = upBefore i)
    (balanceAfter : ∀ i ∈ scope, lowAfter i = upAfter i)
    (fullSink : payment = ∑ i ∈ scope,
      (excess (gap i) (lowAfter i) (upAfter i) -
        excess (gap i) (lowBefore i) (upBefore i))) :
    payment = 0 := by
  rw [fullSink]
  apply Finset.sum_eq_zero
  intro i hi
  rw [equal_conjugates_zero_excess _ _ _ (balanceAfter i hi),
    equal_conjugates_zero_excess _ _ _ (balanceBefore i hi), sub_self]

/-- When a meter resolves a positive input, equal material reads force
that amount into the remainder of a complete ledger. -/
theorem remaining_channel (input before after residue : ℝ)
    (same : after = before)
    (ledger : input = after - before + residue)
    (positive : 0 < input) :
    0 < residue := by
  linarith

end OPH.MamenasVisser.MaterialSink
